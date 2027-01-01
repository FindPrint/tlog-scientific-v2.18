"""Clinical case-mix and GEO extension. Only aggregated outputs. See PLAN.md."""
from pathlib import Path
import hashlib
import json
import sys
import zipfile
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[1]))
from audit_independent.survival import reanalyse as s

STUDIES = {'TCGA': 'paad_tcga_pan_can_atlas_2018', 'CPTAC': 'paad_cptac_2021'}
CORE = ['age', 'male', 'node']
STAGE = ['age', 'male', 'stageII', 'stageIII_IV']
S1 = 'cancers-411370-Table S1.xlsx'
GENES = ['INHBA', 'COL1A1', 'POSTN']


def verify_inputs(folder):
    for item in json.loads((OUT / 'sources.json').read_text(encoding='utf8')):
        f = folder / item['file']
        if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest() != item['sha256']:
            raise ValueError(f'Input missing or changed: {f.name}. Check sources.json before analysis.')


def read_curation(folder):
    # This specific spreadsheet uses shared strings and three columns.
    with zipfile.ZipFile(folder / S1) as z:
        strings = [''.join(node.itertext()) for node in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    rows = []
    for row in sheet.findall('.//{*}row')[2:]:
        d = {}
        for item in row.findall('{*}c'):
            raw = item.findtext('{*}v')
            if raw:
                d[item.get('r')[0]] = strings[int(raw)] if item.get('t') == 's' else raw
        if d.get('B') == '1':
            rows.append((d['A'][:15], d['C']))
    x = pd.DataFrame(rows, columns=['sample_id', 'curation'])
    assert x.sample_id.is_unique and x.curation.eq('PDAC').sum() == 151
    return x


def clinical(folder, study):
    tcga = study == 'TCGA'
    label = s.PAAD if tcga else s.EXT
    d = pd.read_csv(s.DATA / s.CONFIG[label][0])
    for scope, key, idx in [('PATIENT','patientId','patient_id'), ('SAMPLE','sampleId','sample_id')]:
        path = folder / (STUDIES[study] + '_' + scope + '.json')
        records = pd.DataFrame(json.loads(path.read_text(encoding='utf8')))
        assert records.studyId.eq(STUDIES[study]).all()
        frame = records.pivot(index=key, columns='clinicalAttributeId', values='value')
        assert d[idx].isin(frame.index).all()
        if scope == 'SAMPLE':
            links = records[[key, 'patientId']].drop_duplicates().set_index(key)
            assert (links.loc[d.sample_id,'patientId'].to_numpy() == d.patient_id).all()
        d = d.merge(frame, left_on=idx, right_index=True, how='left', validate='one_to_one')
    if tcga:
        ref = read_curation(folder).set_index('sample_id').curation
        # S1 reports some exclusions as 12-character case identifiers.
        d['curation'] = d.sample_id.map(ref).fillna(d.patient_id.map(ref))
        assert d.curation.notna().all()
        d['ductal'] = d.TUMOR_TYPE.eq('Pancreas Adenocarcinoma, Ductal Type')
        d['curated'] = d.curation.eq('PDAC')
        d['intersection'] = d.curated & d.ductal
        d['hist'] = d.TUMOR_TYPE
        n, stage = d.PATH_N_STAGE, d.AJCC_PATHOLOGIC_TUMOR_STAGE
        month, event = d.OS_MONTHS.astype(float), d.OS_STATUS.map({'1:DECEASED':1, '0:LIVING':0})
    else:
        d['ductal'] = d.HISTOLOGY_DIAGNOSIS.eq('Pancreatic Ductal Adenocarcinoma')
        d['hist'] = d.HISTOLOGY_DIAGNOSIS
        n, stage = d.PATHOLOGIC_STAGING_REGIONAL_LYMPH_NODES_PN, d.TUMOR_STAGE_PATHOLOGICAL
        month = d.FOLLOW_UP_DAYS.astype(float) / 30.4375
        event = d.VITAL_STATUS.map({'Deceased':1, 'Living':0})
        d['stroma'] = pd.to_numeric(d.STROMAL_FRACTION, errors='coerce')
        assert d.stroma.dropna().between(0,100).all()
    assert event.eq(d.os_event).all() and d.AGE.astype(float).eq(d.age).all()
    np.testing.assert_allclose(month, d.os_months, atol=5.1e-5, rtol=0)
    d['male'] = d.SEX.str.upper().map({'MALE':1, 'FEMALE':0})
    d['node'] = n.str.lstrip('p').map({'N0':0, 'N1':1, 'N1B':1, 'N2':1})
    roman = stage.str.upper().str.replace('STAGE ', '', regex=False).str.rstrip('AB')
    stage_code = roman.map({'I':1, 'II':2, 'III':3, 'IV':4})
    d['stageII'] = stage_code.eq(2).astype(float).where(stage_code.notna())
    d['stageIII_IV'] = stage_code.gt(2).astype(float).where(stage_code.notna())
    return d


def association(df, study, subset, model, terms):
    cols = [s.INH] + terms
    complete = df.dropna(subset=cols)
    fit = s.cox(complete, cols)
    return dict(study=study, subset=subset, model=model, adjust=' + '.join(terms) or 'none',
                n=len(complete), excluded=len(df)-len(complete), deaths=complete.os_event.sum(),
                **s.estimate(fit.beta[0], fit.se[0]), ph_logtime_p=fit.ph_term_p[0])


def transport(frames, rule, terms):
    tr = frames['TCGA'].loc[frames['TCGA'][rule]].dropna(subset=terms)
    te = frames['CPTAC'].loc[frames['CPTAC'].ductal].dropna(subset=terms)
    n = len(te)
    w = np.vstack([np.ones(n), np.random.default_rng(s.SEED).multinomial(n, np.ones(n)/n, size=s.N_BOOT)])
    t, e = te.os_months.to_numpy(), te.os_event.to_numpy()
    base = s.cox(tr, terms)
    plus = s.cox(tr, terms+[s.INH])
    observed = s.km(t, e, w, 12)[0]
    stats = []
    for metric, fn in [('C', lambda f: s.harrell(t, e, w, f.linear(te))),
                       ('Brier_12m', lambda f: s.brier(t, e, w, f.survival(te,12), 12)),
                       ('pred_minus_KM_12m', lambda f: w @ f.survival(te,12)/n - observed)]:
        ref, aug = fn(base), fn(plus)
        lo, hi = np.quantile(aug[1:] - ref[1:], [.025, .975])
        stats.append(dict(train_rule=rule, comparator='+'.join(terms), n_train=len(tr), n_test=n,
                          test_deaths=e.sum(), metric=metric, base=ref[0], plus=aug[0],
                          delta=aug[0]-ref[0], delta_lo=lo, delta_hi=hi, observed_km12=observed[0]))
    return stats


def write(rows, filename):
    pd.DataFrame(rows).to_csv(OUT / filename, index=False, float_format='%.10g', lineterminator='\n')


def analyse_clinical(folder):
    frames = {k: clinical(folder,k) for k in STUDIES}
    fits, flow, transfer = [], [], []
    for study, d in frames.items():
        flow.extend(dict(study=study, field=key, label=name, n=n) for key in
                    (['hist','curation','ICD_O_3_HISTOLOGY'] if study=='TCGA' else ['hist'])
                    for name,n in d[key].fillna('not matched').value_counts().items())
        groups = {'source':d, 'ductal':d[d.ductal]}
        if study == 'TCGA':
            groups['curated'] = d[d.curated]
            groups['intersection'] = d[d.curated & d.ductal]
        for rule, group in groups.items():
            cc = s.CONFIG[s.PAAD if study=='TCGA' else s.EXT][1][1:]
            models = {'original':cc, 'age_only':['age'], 'node':CORE, 'stage':STAGE}
            if study=='CPTAC':
                models['node_stroma'] = CORE + ['stroma']
            for name, terms in models.items():
                fits.append(association(group, study, rule, name, terms))
    for rule in ['ductal','curated','intersection']:
        for terms in [CORE,STAGE]:
            transfer.extend(transport(frames, rule, terms))
    write(flow, 'histology.csv')
    write(fits, 'clinical.csv')
    write(transfer, 'clinical_transfer.csv')
    # Added after viewing the subset fits to compare with the original pooled claim.
    pool = []
    df = pd.DataFrame(fits)
    for rule in ['source','ductal','curated','intersection']:
        ext = 'source' if rule == 'source' else 'ductal'
        for model in ['original','age_only','node','stage']:
            x = df[df.model.eq(model) & ((df.study.eq('TCGA') & df.subset.eq(rule)) |
                                         (df.study.eq('CPTAC') & df.subset.eq(ext)))]
            assert len(x) == 2
            w = x.se**(-2)
            beta = np.average(x.beta,weights=w)
            pool.append(dict(TCGA=rule,CPTAC=ext,model=model,n=x.n.sum(),deaths=x.deaths.sum(),
                             **s.estimate(beta,1/np.sqrt(w.sum()))))
    write(pool,'pooled_sensitivity.csv')
    print(pd.DataFrame(fits)[['study','subset','model','n','deaths','hr','lo95','hi95','p']].to_string(index=False))
    print(pd.DataFrame(transfer).query("metric=='C'").to_string(index=False))
