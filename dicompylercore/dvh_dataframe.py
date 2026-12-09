"""Tabular export of existing DVH data without resampling."""

from collections.abc import Mapping

import numpy as np

from dicompylercore.dvh import DVH


_INDEX = ("sample_id", "structure_id", "bin_index")
_COLUMNS = ("bin_left", "bin_right", "count", "dose_units",
            "volume_units", "dvh_type")


def _combine(arrays):
    """Preserve scalar values even if arrays have different numeric dtypes."""
    if not arrays:
        return np.array([], dtype=float)
    if len({a.dtype for a in arrays}) == 1:
        return np.concatenate(arrays)
    # A common NumPy dtype can round large integers mixed with floats.
    return np.concatenate([a.astype(object) for a in arrays])


def to_dataframe(dvhs):
    """Export existing DVHs as a long-form pandas DataFrame.

    Parameters
    ----------
    dvhs : Mapping
        Maps (sample_id, structure_id) pairs of nonempty strings to DVH
        objects. Use distinct identifiers for distinct curves, even when
        their structure names match.

    Returns
    -------
    pandas.DataFrame
        Rows indexed by sample_id, structure_id and zero-based bin_index,
        with bin_left, bin_right, count, dose_units, volume_units and
        dvh_type columns. Order follows input iteration order. Numeric
        columns retain their array dtype if shared by all curves; mixed
        dtypes are stored as objects to avoid implicit numeric conversion.
        An empty mapping produces a frame with the same schema.

    Raises
    ------
    ImportError
        If the optional pandas dependency is not installed.
    TypeError
        If the input is not a mapping, or a value is not a DVH.
    ValueError
        If identifiers, array shapes, numeric dtypes or metadata are
        invalid, or a curve has no counts.

    Notes
    -----
    This function exports the stored histogram values and bin boundaries
    only. It neither normalizes nor interpolates them, validates clinical
    correctness, nor combines curves with different units or DVH types.
    Other DVH attributes are not exported. Inputs are not modified.
    """
    try:
        import pandas as pd
    except ImportError as exc:
        raise ImportError(
            "DVH DataFrame export requires pandas: "
            "pip install 'dicompyler-core[dataframe]'"
        ) from exc

    if not isinstance(dvhs, Mapping):
        raise TypeError("dvhs must be a mapping")

    sample_ids, structure_ids, indices = [], [], []
    left, right, counts = [], [], []
    dose_units, volume_units, types = [], [], []

    for key, curve in dvhs.items():
        if (not isinstance(key, tuple) or len(key) != 2
                or any(not isinstance(k, str) or not k for k in key)):
            raise ValueError("keys must be pairs of nonempty strings")
        if not isinstance(curve, DVH):
            raise TypeError("each value must be a DVH")

        bins, values = np.asarray(curve.bins), np.asarray(curve.counts)
        if (bins.ndim != 1 or values.ndim != 1 or not values.size
                or bins.size != values.size + 1):
            raise ValueError("a DVH needs N counts and N+1 bin boundaries")
        if any(a.dtype.kind not in "iuf" for a in (bins, values)):
            raise ValueError("bin boundaries and counts must be real numeric")
        metadata = (curve.dose_units, curve.volume_units, curve.dvh_type)
        if any(not isinstance(v, str) for v in metadata):
            raise ValueError("DVH units and type must be strings")

        n = values.size
        sample_ids.extend([key[0]] * n)
        structure_ids.extend([key[1]] * n)
        indices.extend(range(n))
        left.append(bins[:-1])
        right.append(bins[1:])
        counts.append(values)
        dose_units.extend([metadata[0]] * n)
        volume_units.extend([metadata[1]] * n)
        types.extend([metadata[2]] * n)

    index = pd.MultiIndex.from_arrays(
        [sample_ids, structure_ids, np.asarray(indices, dtype=np.int64)],
        names=_INDEX,
    )
    return pd.DataFrame(
        dict(zip(_COLUMNS, (
            _combine(left), _combine(right), _combine(counts),
            dose_units, volume_units, types,
        ))), index=index,
    )
