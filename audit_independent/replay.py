"""Rebuild in a temporary copy, fail on an unexpected difference. No network."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def run(cwd, *args):
    print('\n>>>', ' '.join(map(str,args)), flush=True)
    subprocess.run([sys.executable,'-B',*map(str,args)], cwd=cwd, check=True)


def approx(x, y):
    if isinstance(x, dict):
        return isinstance(y, dict) and x.keys()==y.keys() and all(approx(x[k],y[k]) for k in x)
    if isinstance(x, list):
        return isinstance(y, list) and len(x)==len(y) and all(approx(i,j) for i,j in zip(x,y))
    if x == y:
        return True
    try:
        return math.isclose(float(x),float(y),rel_tol=1e-7,abs_tol=1e-8)
    except (ValueError,TypeError):
        return False


def compare(a,b):
    if a.read_bytes()==b.read_bytes():
        return 'byte-identical'
    if a.suffix=='.csv':
        def load(path):
            with path.open(encoding='utf8',newline='') as f:
                return list(csv.reader(f))
    else:
        def load(path):
            return json.loads(path.read_bytes())
    if not approx(load(a),load(b)):
        raise ValueError('Numerical replay mismatch in '+a.name)
    return 'within numeric tolerance'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,default=ROOT.parent/'inputs')
    parser.add_argument('--full',action='store_true',help='Also regenerate upstream results from an empty directory')
    parser.add_argument('--verify-only',action='store_true',help='Check bundle and upstream manifests only')
    parser.add_argument('--keep-work',action='store_true',help='Keep the temporary upstream replay directory for inspection')
    opts=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    os.environ.update(PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    manifest=ROOT.parent/'BUNDLE.sha256'
    if manifest.exists():
        lines=manifest.read_text(encoding='utf8').splitlines()
        for line in lines:
            h, name=line.split('  ',1)
            if hashlib.sha256((ROOT.parent/name).read_bytes()).hexdigest()!=h:
                raise ValueError('Bundle file missing or changed: '+name)
        print('Bundle hashes checked:',len(lines))
    data=opts.inputs.resolve()
    # Keep the replay on the same filesystem and near the study root. The
    # original CLI embeds a local source path in one anchor JSON, so Windows'
    # generic %TEMP% can otherwise introduce avoidable path-sensitive output.
    temp_context = tempfile.TemporaryDirectory(prefix='.audit-replay-', dir=ROOT.parent)
    temp = temp_context.name
    try:
        target=Path(temp)/'work'
        target.mkdir()
        for line in (ROOT/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
            name=line.split('  ',1)[1]
            (target/name).parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/name,target/name)
        shutil.copyfile(ROOT/'SHA256SUMS.txt',target/'SHA256SUMS.txt')
        audit=target/'audit_independent'
        shutil.copytree(HERE,audit,ignore=shutil.ignore_patterns('__pycache__','.pytest_cache'))
        shutil.copytree(ROOT/'results',target/'results')
        run(target,'audit_independent/provenance/verify.py')
        if opts.verify_only:
            return
        if opts.full:
            clean=Path(temp)/'empty'
            shutil.copytree(target,clean,ignore=shutil.ignore_patterns('results','audit_independent'))
            run(clean,'reproduce.py')
            run(clean,'-m','pytest','-p','no:cacheprovider','-q','tests')
            run(target,'audit_independent/provenance/verify.py','--compare-run',clean,'--allow-source-path')
        sets = {
            'survival': ['cohorts.csv','cox.csv','logrank.csv','meta.csv','time_split.csv',
                         'transfer.csv','transfer_slopes.csv'],
            'pancreas': ['clinical.csv','clinical_transfer.csv','histology.csv','pooled_sensitivity.csv',
                         'geo_cox.csv','geo_flow.csv','crosscheck.csv'],
            'tissue': ['tissue_contrasts.csv'],
            'registry': ['counts.json','nct_index.json'],
            'cardio': ['control_checks.json','frozen_transfer.csv','pair_out.csv'],
            'foundations': ['checks.json']}
        paths = [Path(sub)/file for sub,files in sets.items() for file in files]
        for p in paths:
            (audit/p).unlink()
        run(target,'audit_independent/survival/reanalyse.py')
        run(target,'-m','pytest','-p','no:cacheprovider','-q','audit_independent/survival/test_reanalyse.py')
        run(target,'audit_independent/pancreas/run.py',data)
        run(target,'audit_independent/pancreas/crosscheck.py',data)
        run(target,'audit_independent/tissue/audit_inhba.py','--data',data)
        run(target,'audit_independent/registry/search.py','--cache',data/'registry')
        optional=[]
        if (ROOT.parent/'theory').exists():
            optional=['--archive',ROOT.parent/'theory','--source-zip',ROOT.parent/'evidence'/'original_theory.zip']
        run(target,'audit_independent/foundations/check.py',*optional)
        run(target,'audit_independent/cardio/audit_a5.py')
        for p in paths:
            print(p,compare(HERE/p,audit/p))
        print('Audit replay OK:',len(paths),'outputs. See provenance/release.json for the separate upstream byte test.')
    finally:
        if opts.keep_work:
            print('Kept temporary replay directory:',temp)
            temp_context._finalizer.detach()
        else:
            temp_context.cleanup()


if __name__=='__main__':
    main()
