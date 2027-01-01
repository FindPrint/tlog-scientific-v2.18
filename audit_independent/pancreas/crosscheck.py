"""Optional cross-check with statsmodels PHReg on the same eligible data."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
import statsmodels

from extension import OUT, STUDIES, s, verify_inputs, clinical, write
from geo import PLATFORMS, matrix, select


def check(d, row):
    terms = [s.INH] + ([] if row.adjust == 'none' else row.adjust.split(' + '))
    x = d.dropna(subset=terms)
    assert len(x) == row.n and x.os_event.sum() == row.deaths
    fit = PHReg(x.os_months.to_numpy(), x[terms].to_numpy(dtype=float),
                status=x.os_event.to_numpy(), ties='efron').fit()
    diff = np.abs(np.array([row.beta, row.se, row.p]) - [fit.params[0], fit.bse[0], fit.pvalues[0]])
    if not np.isfinite(diff).all() or diff.max() > 1e-7:
        raise ValueError((row.study, row.subset, row.model, diff))
    return dict(study=row.study, subset=row.subset, model=row.model, n=row.n,
                PHReg_version=statsmodels.__version__, max_abs_error=diff.max())


def main(folder):
    verify_inputs(folder)
    cohorts = {name: clinical(folder, name) for name in STUDIES}
    checks = []
    for row in pd.read_csv(OUT/'clinical.csv').itertuples():
        x = cohorts[row.study]
        if row.subset != 'source':
            x = x[x[row.subset]]
        checks.append(check(x, row))
    geo = {name:select(matrix(folder, name)[0],name)[0] for name in PLATFORMS}
    for row in pd.read_csv(OUT/'geo_cox.csv').itertuples():
        checks.append(check(geo[row.study], row))
    assert len(checks) == 42
    write(checks, 'crosscheck.csv')
    print('PHReg check passed for',len(checks),'models. Max error',max(r['max_abs_error'] for r in checks))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path)
    main(parser.parse_args().inputs)
