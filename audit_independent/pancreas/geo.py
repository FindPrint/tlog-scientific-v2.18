"""GEO series extension. Process only the required gene rows and outcome metadata."""
import csv
import gzip
import numpy as np
import pandas as pd
from extension import GENES, s, write, association

PLATFORMS = {'GSE21501':'GPL4133.annot.gz', 'GSE57495':'GPL15048.txt',
             'GSE62452':'GPL6244.annot.gz', 'GSE71729':None}


def probes(folder, platform):
    if platform is None:
        return {gene:gene for gene in GENES}
    mapping = {}
    opener = gzip.open if platform.endswith('.gz') else open
    with opener(folder / platform,'rt',encoding='latin1') as f:
        for line in f:
            if line.startswith('!platform_table_begin'):
                break
        header = next(f).rstrip().split('\t')
        j = header.index('Gene symbol' if 'Gene symbol' in header else 'GeneSymbol')
        for line in f:
            if line.startswith('!platform_table_end'):
                break
            fields = line.split('\t')
            symbols = {i.strip() for i in fields[j].split('///') if i.strip()}
            if len(symbols) == 1 and symbols.issubset(GENES):
                mapping[fields[0]] = symbols.pop()
    assert set(mapping.values()) == set(GENES)
    return mapping


def matrix(folder, study):
    mapping = probes(folder, PLATFORMS[study])
    ch = '2' if study in ('GSE21501','GSE71729') else '1'
    spec = '!Sample_characteristics_ch'+ch
    meta, rows, ids = [], {g:[] for g in GENES}, {g:[] for g in GENES}
    with gzip.open(folder / (study+'.gz'),'rt',encoding='utf8',errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_geo_accession'):
                acc = next(csv.reader([line], delimiter='\t'))[1:]
                meta = [{} for i in acc]
            if line.startswith(spec):
                values = next(csv.reader([line], delimiter='\t'))[1:]
                assert len(values) == len(meta)
                for record, value in zip(meta, values):
                    key, sep, data = value.partition(':')
                    if sep:
                        record[key.lower().strip()] = data.strip()
            if line.startswith('!series_matrix_table_begin'):
                assert next(csv.reader([next(f)], delimiter='\t'))[1:] == acc
                break
        for line in f:
            probe = line.split('\t',1)[0].strip('"')
            if probe in mapping:
                row = next(csv.reader([line], delimiter='\t'))[1:]
                assert len(row) == len(meta)
                rows[mapping[probe]].append(pd.to_numeric(pd.Series(row),errors='coerce').to_numpy())
                ids[mapping[probe]].append(probe)
    assert len(set(acc)) == len(meta)
    d = pd.DataFrame(meta)
    for gene in GENES:
        assert len(rows[gene]) > 0
        d[gene] = np.nanmedian(rows[gene],axis=0)
    return d,ids


def select(d, study):
    d = d.copy()
    if study == 'GSE21501':
        eligible = d.tissue.eq('Patient Primary Pancreatic Tumor')
        tm, ev = d['os time'], d['os event']
        d['T'] = pd.to_numeric(d['t stage'],errors='coerce')
        d['N'] = pd.to_numeric(d['n stage'],errors='coerce')
        terms = ['T','N']
    elif study == 'GSE57495':
        eligible = np.ones(len(d),dtype=bool)
        tm, ev = d['overall survival (month)'],d['vital.status'].map({'DEAD':1,'ALIVE':0})
        d['IIB'] = d.stage.eq('2B').astype(int)
        d['IIA'] = d.stage.eq('2A').astype(int)
        terms = ['IIA','IIB']
    elif study == 'GSE62452':
        eligible = d.tissue.eq('Pancreatic tumor')
        tm, ev = d['survival months'],d['survival status']
        d['IIB'] = d.stage.eq('IIB').astype(int)
        d['higher'] = d.stage.isin(['III','IV','IVA','IVB','>IIB']).astype(int)
        terms = ['IIB','higher']
    else:
        eligible = d['tissue type'].eq('Primary')
        tm, ev = d['survival_months'],d['death_event_1death_0censor']
        d['basal'] = d['tumor_subtype_0na_1classical_2basal'].map({'1':0,'2':1})
        d['activated'] = d['stroma_subtype_0na_1low_2normal_3activated'].map({'1':0,'2':0,'3':1})
        terms = ['basal','activated']
    d['os_months'] = pd.to_numeric(tm, errors='coerce')
    d['os_event'] = pd.to_numeric(ev, errors='coerce')
    flow = dict(study=study, columns=len(d), tumor=int(eligible.sum()))
    x = d.loc[eligible].copy()
    x = x.loc[x.os_months.notna() & x.os_event.isin([0,1])]
    flow.update(known_outcome=len(x), nonpositive_time=int(x.os_months.le(0).sum()))
    x = x.loc[x.os_months.gt(0) & x.INHBA.notna()].copy()
    for gene in GENES:
        x[gene] = (x[gene] - x[gene].mean()) / x[gene].std(ddof=1)
    x[s.INH] = x.INHBA
    x['proxy'] = (x.COL1A1+x.POSTN)/2
    flow.update(included=len(x), events=int(x.os_event.sum()), r_proxy=x.INHBA.corr(x.proxy))
    return x,terms,flow


def main(folder):
    rows, flow = [], []
    for study in PLATFORMS:
        d,ids = matrix(folder,study)
        x,terms,stats = select(d,study)
        for gene in GENES:
            stats[gene+'_probes'] = '|'.join(ids[gene])
        flow.append(stats)
        for name, cols in [('simple',[]),('annotated',terms),('proxy',['proxy']),('both',terms+['proxy'])]:
            rows.append(association(x,study,'tumor_OS',name,cols))
    out = pd.DataFrame(rows)
    mask = out.model.eq('simple')
    out.loc[mask,'q_primary_BH4'] = s.bh(out.loc[mask,'p'])
    out.loc[~mask,'q_secondary_BH12'] = s.bh(out.loc[~mask,'p'])
    print(pd.DataFrame(flow).to_string(index=False))
    print(out[['study','model','n','deaths','hr','lo95','hi95','p','q_primary_BH4']].to_string(index=False))
    write(flow, 'geo_flow.csv')
    write(out, 'geo_cox.csv')
