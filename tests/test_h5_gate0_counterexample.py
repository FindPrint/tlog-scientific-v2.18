"""Exact-rational tests for H5 Gate 0 spatial-scale counterexample and notes."""
from fractions import Fraction as F
from pathlib import Path

import pytest

from study_c import h5_gate0_counterexample as h5

ROOT = Path(__file__).resolve().parents[1]


def test_h5_exact_rational_counterexample():
    result = h5.run_counterexample()
    assert result["synthetic_binary_grid"] == "16x16"
    assert result["side_in_pixels"] == [1, 2, 4, 8]
    assert result["mean"] == ["1/2", "1/2", "1/2", "1/2"]
    assert result["variance"] == ["1/4", "5/32", "1/8", "1/16"]
    assert result["inverse_variance"] == ["4", "32/5", "8", "16"]
    assert F(result["q"]) == F(2, 3) and F(result["q"]) > 0
    assert F(result["c"]) == F(56, 15) and F(result["c"]) > 0
    assert F(result["fourth_prediction_inverse"]) == F(136, 15)
    assert F(result["fourth_actual_inverse"]) == F(16)
    assert F(result["relative_error_inverse"]) == F(13, 30)
    assert F(result["four_scale_identity_residual"]) == F(416, 25)
    assert result["four_scale_identity_holds"] is False
    assert result["reduced_flow_status"] == "incompatible"
    assert result["flow_compatible"] is False


def test_h5_exact_flow_profile_satisfies_four_scale_identity():
    # Exact recurrence v_{j+1} = q * v_j + c for doubled scales (e.g. k = 1 -> q = 1/2, c > 0)
    v0 = F(4, 1)
    q = F(1, 2)
    c = F(3, 1)
    v1 = q * v0 + c
    v2 = q * v1 + c
    v3 = q * v2 + c
    q_hat, c_hat, v3_hat = h5.predict_fourth_inverse(v0, v1, v2)
    assert q_hat == q
    assert c_hat == c
    assert v3_hat == v3
    assert h5.verify_four_scale_identity(v0, v1, v2, v3) == 0
    assert h5.reduced_flow_status(v0, v1, v2, v3) == "compatible"


def test_h5_degenerate_constant_variance_raises():
    with pytest.raises(ValueError, match="Degenerate"):
        h5.predict_fourth_inverse(F(8, 1), F(8, 1), F(8, 1))
    with pytest.raises(ValueError, match="Zero variance"):
        h5.multiscale_stromal_variance([[1, 1], [1, 1]], sides=(1, 2))


def test_h5_gate0_docs_exist_and_link_in_repo():
    fr = (ROOT / "study_c" / "H5_PORTE_0_FR.md").read_text(encoding="utf-8")
    en = (ROOT / "study_c" / "H5_GATE_0_EN.md").read_text(encoding="utf-8")
    for text in (fr, en):
        assert "h5_gate0_counterexample.py" in text
        assert "H3_PROOF_R11_FR_EN.md" in text
        assert "136/15" in text


@pytest.mark.parametrize("mask, expected, coefficients", [
    ("plateau", (4, 8, 8, 8), (0, 8)),
    ("geometric", (4, 16, 64, 256), (4, 0)),
])
def test_zero_residual_does_not_ensure_admissibility(mask, expected, coefficients):
    def bit(i, j):
        if mask == "plateau":
            return int(j >= 8) if i < 8 else (i + j) % 2
        return (int(i >= 8) + (i & j & 7).bit_count()) % 2

    grid = [[bit(i, j) for j in range(16)] for i in range(16)]
    _, _, v = h5.multiscale_stromal_variance(grid)
    assert tuple(v) == expected
    assert h5.verify_four_scale_identity(*v) == 0
    q, c, prediction = h5.predict_fourth_inverse(*v[:3])
    assert (q, c) == coefficients and prediction == v[3]
    assert h5.reduced_flow_status(*v) == "incompatible"


@pytest.mark.parametrize("profile, status", [
    ((4, 5, 7, 11), "incompatible"),  # q = 2 and c = -3
    ((4, 4, 4, 5), "incompatible"),
    ((4, 4, 4, 4), "constant_unidentified"),
    ((4, 5, 6, 7), "compatible"),  # q = 1, k = 0
])
def test_reduced_flow_edge_cases(profile, status):
    v = tuple(map(F, profile))
    assert h5.verify_four_scale_identity(*v) == 0
    assert h5.reduced_flow_status(*v) == status
    with pytest.raises(ValueError, match="positive"):
        h5.reduced_flow_status(F(0), *v[1:])
