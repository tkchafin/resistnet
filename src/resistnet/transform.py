import numbers

import numpy as np
import pandas as pd

"""
Transformations from Peterman et al. (2018) ResistanceGA package
Full Citation:
Peterman, W. E. 2018. ResistanceGA: An R package for the optimization
of resistance surfaces using genetic algorithms. Methods in Ecology
and Evolution doi:10.1111/2041-210X.12984
GitHub: https://github.com/wpeterman/ResistanceGA
"""


def rescaleCols(df, m, M):
    if not isinstance(df, (pd.DataFrame, pd.Series)):
        raise TypeError("Input 'df' must be a pandas DataFrame or Series.")

    if not (isinstance(m, (int, float)) and isinstance(M, (int, float))):
        raise ValueError("'m' and 'M' must be numeric values.")

    if M <= m:
        raise ValueError(
            "The maximum value M must be greater than the minimum value m."
            )

    # Convert Series to DataFrame for uniform processing
    series = False
    if isinstance(df, pd.Series):
        series = True
        df = df.to_frame()

    # Check for empty input
    if df.empty or df.size == 0:
        raise ValueError("Input is empty.")

    # Perform rescaling
    rescaled_df = df.copy()
    rescaled_df -= rescaled_df.min()
    rescaled_df /= rescaled_df.max()
    rescaled_df = (rescaled_df * (M - m)) + m

    # Convert back to Series if the original input was a Series
    if series:
        return rescaled_df.iloc[:, 0]
    return rescaled_df


def ricker(dat, shape, ceiling):
    """
    Apply the Ricker model transformation to data.

    This function transforms the input data using the Ricker model. Before
    applying the transformation, it validates the inputs to ensure they meet
    the expected criteria.

    Args:
        dat: The input data, expected to be a numeric array or similar
             iterable.
        shape: The shape parameter of the Ricker model, must be a numeric value
               and non-zero.
        ceiling: The ceiling parameter of the Ricker model, must be a numeric
                 value.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    return ceiling * dat * np.exp(-1 * dat / shape) + 1


def invRicker(dat, shape, ceiling):
    """
    Apply the inverse Ricker model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the Ricker model.
        ceiling: The ceiling parameter of the Ricker model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    return (-1 * ceiling) * dat * np.exp(-1 * dat / shape) - 1


def revInvRicker(dat, shape, ceiling):
    """
    Apply the reverse inverse Ricker model transformation to data: the
    inverse Ricker of the reversed data (as Inv.Rev.Ricker in ResistanceGA).

    Args:
        dat: The input data.
        shape: The shape parameter of the Ricker model.
        ceiling: The ceiling parameter of the Ricker model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    d = rescaleCols((-1 * dat), min(dat), max(dat))
    return invRicker(d, shape, ceiling)


def revRicker(dat, shape, ceiling):
    """
    Apply the reverse Ricker model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the Ricker model.
        ceiling: The ceiling parameter of the Ricker model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    d = rescaleCols((-1 * dat), min(dat), max(dat))
    return ricker(d, shape, ceiling)


def monomolecular(dat, shape, ceiling):
    """
    Apply the monomolecular model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the monomolecular model.
        ceiling: The ceiling parameter of the monomolecular model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    return ceiling * (1 - np.exp(-1 * dat / shape)) + 1


def invMonomolecular(dat, shape, ceiling):
    """
    Apply the inverse monomolecular model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the monomolecular model.
        ceiling: The ceiling parameter of the monomolecular model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    d = ceiling * np.exp(-1 * dat / shape)
    return (d - min(d)) + 1


def revInvMonomolecular(dat, shape, ceiling):
    """
    Apply the reverse inverse monomolecular model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the monomolecular model.
        ceiling: The ceiling parameter of the monomolecular model.

    Returns:
        pandas.DataFrame: The transformed and rescaled DataFrame.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    d = rescaleCols((-1 * dat), min(dat), max(dat))
    return invMonomolecular(d, shape, ceiling)


def revMonomolecular(dat, shape, ceiling):
    """
    Apply the reverse monomolecular model transformation to data.

    Args:
        dat: The input data.
        shape: The shape parameter of the monomolecular model.
        ceiling: The ceiling parameter of the monomolecular model.

    Returns:
        ndarray: The transformed data.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    validate_arguments(dat, shape, ceiling)
    d = rescaleCols((-1 * dat), min(dat), max(dat))
    return monomolecular(d, shape, ceiling)


TRANSFORMATIONS = {
    1: ricker,
    2: revRicker,
    3: invRicker,
    4: revInvRicker,
    5: monomolecular,
    6: revMonomolecular,
    7: invMonomolecular,
    8: revInvMonomolecular,
}


def apply_transformation(dat, transformation, shape):
    """
    Applies a transformation by its code (0 or shape 0 = none), before the
    result is rescaled.

    Args:
        dat (pd.Series): Variable values (rescaled to 0-10).
        transformation (int): Transformation code, 0-8.
        shape (float): Shape parameter.

    Returns:
        pd.Series: The transformed values.
    """
    transformation = int(transformation)
    if transformation == 0 or shape == 0:
        return dat
    if transformation not in TRANSFORMATIONS:
        print("WARNING: Invalid transformation type.")
        return dat
    return TRANSFORMATIONS[transformation](dat, shape, 1)


def validate_arguments(dat, shape, ceiling):
    """
    Validate the input arguments for transformation functions.

    Args:
        dat: The input data, expected to be a numeric array or similar
             iterable.
        shape: A numeric value representing a parameter of the transformation.
        ceiling: A numeric value representing another parameter of the
                 transformation.

    Raises:
        TypeError: If 'dat' is not a numeric array.
        ValueError: If 'shape' or 'ceiling' is not a numeric value, or if
                    'shape' is zero.
    """
    if not isinstance(dat, (pd.Series)):
        raise TypeError(
            "Input 'dat' must be a pd.Series"
        )

    # numbers.Real includes numpy's scalar types (e.g. values read back from
    # a DataFrame row)
    if not (isinstance(shape, numbers.Real) and
            isinstance(ceiling, numbers.Real)):
        raise ValueError("'shape' and 'ceiling' must be numeric values.")

    if shape == 0:
        raise ValueError("'shape' must not be zero.")


# --------------------------------------------------------------------------
# The same transformations on float arrays, for the model search's inner
# loop (pandas' per-operation overhead was most of a selection's time). The
# arithmetic is that of the functions above, operation for operation (each
# pandas operation is the same NumPy ufunc on the column's values), so the
# values are identical; tests compare them bit for bit.
# --------------------------------------------------------------------------
def _rescale_values(x, m, M):
    """rescaleCols() of a float array without NaN"""
    y = x - x.min()
    y = y / y.max()
    return (y * (M - m)) + m


def _reversed_values(x):
    """rescaleCols((-1 * dat), min(dat), max(dat)), as the rev* forms"""
    return _rescale_values(-1 * x, x.min(), x.max())


def _ricker_values(x, s):
    return 1 * x * np.exp(-1 * x / s) + 1


def _inv_ricker_values(x, s):
    return (-1 * 1) * x * np.exp(-1 * x / s) - 1


def _mono_values(x, s):
    return 1 * (1 - np.exp(-1 * x / s)) + 1


def _inv_mono_values(x, s):
    d = 1 * np.exp(-1 * x / s)
    return (d - d.min()) + 1


_VALUES = {
    1: _ricker_values,
    2: lambda x, s: _ricker_values(_reversed_values(x), s),
    3: _inv_ricker_values,
    4: lambda x, s: _inv_ricker_values(_reversed_values(x), s),
    5: _mono_values,
    6: lambda x, s: _mono_values(_reversed_values(x), s),
    7: _inv_mono_values,
    8: lambda x, s: _inv_mono_values(_reversed_values(x), s),
}


def transform01_values(x, transformation, shape):
    """
    apply_transformation() then rescaleCols(..., 0, 1) (as
    ResistanceNetwork.transform()) on a float array without NaN: the same
    values, without pandas.

    Returns:
        numpy.ndarray, or None for a code apply_transformation() does not
        know (the caller then uses the pandas functions, which warn).
    """
    t = int(transformation)
    if t == 0 or shape == 0:
        d = x
    elif t in _VALUES:
        d = _VALUES[t](x, shape)
    else:
        return None
    return _rescale_values(d, 0, 1)
