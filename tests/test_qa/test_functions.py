import pytest

from f4enix.qa.functions import compute_uf


def test_compute_uf():
    rand_errors = {
        "VV": [0.04, 0.2, 0.07, 0.1, 0.1],
        "BLKT": [0.04, 0.1, 0.1, 0.1],
        "Divertor": [0.04, 0.1, 0.1, 0.1],
    }

    sys_errors = {
        "VV": [0.1],
    }

    df = compute_uf(rand_errors, sys_errors, confidence_target=0.95)
    assert not df.empty
    assert df["UF (one-sided)"].values.tolist() == [1.4817, 1.2924, 1.2924]


def test_empty_components():
    empty = compute_uf(sys_errs={"ignored": [0.1]})
    assert empty.empty
    assert empty.index.name == "Component"
    assert empty.columns.equals(compute_uf({"A": [0.1]}).columns)


def test_zero_random_uncertainty():
    df = compute_uf({"A": [], "B": [0.0]}, {"A": [0.1, 0.2]})
    assert df["P-val"].isna().all()
    for side in ("one-sided", "two-sided"):
        assert df[f"UF ({side})"].tolist() == [1.32, 1.0]


@pytest.mark.parametrize("target", [0, 1, float("nan")])
def test_invalid_confidence(target):
    with pytest.raises(ValueError, match="confidence_target"):
        compute_uf({"A": [0.1]}, confidence_target=target)


@pytest.mark.parametrize("error", [0.001, float("inf")])
def test_invalid_uncertainty_identifies_component(error):
    with pytest.raises(ValueError, match="component 'A'"):
        compute_uf({"A": [error]}, {"A": [0.1]})
