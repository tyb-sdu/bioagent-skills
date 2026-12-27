"""Holm step-down adjusted p values across the tests requested in one protein comparison."""


def holm(primary, sensitivity=()):
    """Return two arrays in input order. Count each primary test just once."""
    import numpy as np

    first, second = np.asarray(primary, dtype=float), np.asarray(sensitivity, dtype=float)
    if first.ndim != 1 or second.ndim != 1:
        raise ValueError("Expected vectors of raw P values")
    p = np.concatenate((first, second))
    if not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Invalid raw P values")
    order = np.argsort(p, kind="stable")
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1., np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted[:len(first)], adjusted[len(first):]
