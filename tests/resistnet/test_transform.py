import pytest
import numpy as np
import pandas as pd
import resistnet.transform as tr


@pytest.fixture
def example_data():
    dat = pd.Series(np.random.uniform(0, 5, size=(10)))
    return dat


@pytest.mark.parametrize("data, m, M, expected_exception", [
    # Test with valid DataFrame and range
    (pd.DataFrame({'A': [1, 2, 3], 'B': [4, 5, 6]}), 0, 10, None),
    # Test with valid Series and range
    (pd.Series([1, 2, 3]), 0, 10, None),
    # Test with invalid range (M <= m)
    (pd.DataFrame({'A': [1, 2, 3], 'B': [4, 5, 6]}), 5, 5, ValueError),
    # Test with non-DataFrame input
    ([1, 2, 3], 0, 10, TypeError),
    # Test with empty DataFrame
    (pd.DataFrame(), 0, 10, ValueError)
])
def test_rescaleCols(data, m, M, expected_exception):
    if expected_exception:
        with pytest.raises(expected_exception):
            tr.rescaleCols(data, m, M)
    else:
        rescaled_df = tr.rescaleCols(data, m, M)
        assert rescaled_df.min().min() >= m
        assert rescaled_df.max().max() <= M
        assert rescaled_df.shape == data.shape


# Parameterized test for transformation functions
@pytest.mark.parametrize("function", [
    tr.ricker,
    tr.invRicker,
    tr.revInvRicker,
    tr.revRicker,
    tr.monomolecular,
    tr.invMonomolecular,
    tr.revInvMonomolecular,
    tr.revMonomolecular
])
@pytest.mark.parametrize("shape, ceiling, expected_exception", [
    (2, 10, None),  # valid inputs
    (0, 10, ValueError),  # invalid shape (zero)
    ('invalid', 10, ValueError),  # invalid type for shape
])
def test_transformations(function, shape, ceiling, expected_exception,
                         example_data):
    if expected_exception:
        with pytest.raises(expected_exception):
            function(example_data, shape, ceiling)
    else:
        transformed_data = function(example_data, shape, ceiling)
        assert isinstance(transformed_data, (np.ndarray, pd.Series))


def test_reverse_inverse_ricker():
    # As Inv.Rev.Ricker in ResistanceGA: the inverse Ricker of the reversed
    # data (it was the inverse of the inverse Ricker, i.e. the Ricker)
    x = pd.Series(np.linspace(0, 10, 51))
    np.testing.assert_allclose(tr.revInvRicker(x, 3, 1),
                               tr.invRicker(10 - x, 3, 1))


def test_transformations_distinct():
    # After rescaling to 0-1, the eight transformations all differ
    x = pd.Series(np.linspace(0, 10, 51))
    curves = []
    for t in range(1, 9):
        y = tr.apply_transformation(x, t, 3)
        curves.append(tr.rescaleCols(y, 0, 1).to_numpy())
    for i in range(8):
        for j in range(i + 1, 8):
            assert np.abs(curves[i] - curves[j]).max() > 0.05, (i + 1, j + 1)
    # No transformation (code 0, or shape 0) returns the data unchanged
    assert tr.apply_transformation(x, 0, 3) is x
    assert tr.apply_transformation(x, 5, 0) is x


def test_numpy_shape_accepted():
    # Shapes read back from a DataFrame row are numpy scalars
    x = pd.Series(np.linspace(0, 10, 11))
    for shape in [np.int64(3), np.float64(3.0)]:
        np.testing.assert_allclose(tr.monomolecular(x, shape, 1),
                                   tr.monomolecular(x, 3, 1))


def test_transformations_match_resistancega():
    # ResistanceGA's own transformation functions, run in R (see
    # reference/README.md): the same curves to rounding error
    import os
    ref = pd.read_csv(os.path.join(os.path.dirname(__file__), "reference",
                                   "resistancega_transformations.tsv"),
                      sep="\t")
    code = {"Ricker": 1, "Rev.Ricker": 2, "Inv.Ricker": 3,
            "Inv.Rev.Ricker": 4, "Monomolecular": 5, "Rev.Monomolecular": 6,
            "Inv.Monomolecular": 7, "Inv.Rev.Monomolecular": 8}
    assert set(ref["transformation"]) == set(code)
    for (name, shape), g in ref.groupby(["transformation", "shape"]):
        x = tr.rescaleCols(pd.Series(g["raw"].to_numpy()), 0, 10)
        y = tr.rescaleCols(tr.apply_transformation(x, code[name], shape), 0,
                           1)
        np.testing.assert_allclose(np.asarray(y), g["value"], atol=1e-12,
                                   err_msg=f"{name}, shape {shape}")


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_transform01_values_bitwise(seed):
    # The array path of the search equals apply_transformation() then
    # rescaleCols(0, 1) (ResistanceNetwork.transform) bit for bit, for
    # every transformation and continuous shapes, on skewed 0-10 data with
    # ties and zeros
    from resistnet.transform import (apply_transformation, rescaleCols,
                                     transform01_values)
    rng = np.random.default_rng(seed)
    raw = np.r_[np.zeros(40), rng.lognormal(0, 2, 400), np.full(5, 3.0)]
    col = rescaleCols(pd.Series(raw, name="v"), 0, 10)
    x = col.to_numpy(dtype=float)
    for t in range(9):
        for s in (1, 1.0001, 1.3719, 2, 3.5, 7.25, 14.99, 15, 50):
            ref = rescaleCols(apply_transformation(col, t, s), 0, 1)
            ref = ref.to_numpy(dtype=float)
            got = transform01_values(x, t, s)
            assert got.dtype == ref.dtype
            assert np.array_equal(got.view(np.uint64), ref.view(np.uint64)), \
                (t, s)
    assert transform01_values(x, 9, 2.0) is None
    assert np.array_equal(transform01_values(x, 5, 0), (x - x.min())
                          / (x - x.min()).max())
