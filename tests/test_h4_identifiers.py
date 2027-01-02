"""Only artificial identifiers. No external files or clinical cohorts."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location(
    "h4_test", Path(__file__).resolve().parents[1] / "study_c" / "h4_data_contract.py"
)
h4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(h4)


def clinical(pids, sids, forbidden=()):
    table = pd.DataFrame({"patient": pids, "sample": sids})
    return h4.verify_clinical_contract(
        table, "patient", "sample", {}, forbidden_overlap_ids=forbidden
    )


@pytest.mark.parametrize("missing", [None, np.nan, pd.NA, pd.NaT, "", " ", " P1", "P1 ", "P1\u00a0"])
@pytest.mark.parametrize("field", ["patient", "sample", "forbidden"])
def test_bad_ids(field, missing):
    fields = {"patient": ["P1"], "sample": ["S1"], "forbidden": []}
    fields[field] = [missing]
    with pytest.raises(h4.DataContractError):
        clinical(fields["patient"], fields["sample"], fields["forbidden"])


@pytest.mark.parametrize("left,right", [
    ([], []), ([], ["P1"]), (["P1"], []), (["P1"], ["P1 "]),
    ([" P1"], ["P1"]), ([None], ["P1"]), (["P1"], [pd.NA]),
    (["P1"], ["P1"]), ("P1", ["P2"]),
])
def test_invalid_split(left, right):
    with pytest.raises(h4.DataContractError):
        h4.verify_disjoint_splits(left, right)


def test_nonempty_unique_and_no_disclosure():
    with pytest.raises(h4.DataContractError):
        clinical([], [])
    with pytest.raises(h4.DataContractError):
        clinical(["P1", "P1"], ["S1", "S2"])
    with pytest.raises(h4.DataContractError):
        clinical(["P1", "P2"], ["S1", "S1"])
    with pytest.raises(h4.DataContractError) as err:
        clinical(["P1"], ["PRIVATE-TEST"], ["PRIVATE-TEST"])
    assert "PRIVATE-TEST" not in str(err.value)


def test_keep_lexical_ids_and_support_generators():
    assert clinical(["01", "1"], ["s", "S"])["n_patients"] == 2
    result = h4.verify_disjoint_splits(iter(["A", "01"]), iter(["a", "1"]))
    assert (result["n_dev"], result["n_eval"], result["shared"]) == (2, 2, 0)
