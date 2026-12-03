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
