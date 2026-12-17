import numpy as np

from f4enix.input.ww_gvr.ratios_calculation import calculate_max_ratio_array


def test_fractional_ratios_for_integer_values():
    ratios = calculate_max_ratio_array(np.array([[[2, 3, 0]]]))
    np.testing.assert_allclose(ratios, [[[1.5, 1.5, 1]]])


def test_calculate_max_ratio_array():
    values = np.array([[[1, 2], [1, 1]], [[1, 1], [1, 0]]])
    expected = np.array([[[2, 2], [1, 2]], [[1, 2], [1, 1]]])
    result = calculate_max_ratio_array(values)
    assert np.allclose(expected, result)
