"""Design-based covariance only. Inputs are prepared weighted PSU contributions.

Each row is one sampling unit in the full year-specific hospital roster. Keep
zero-contribution rows. Columns are months (or other simultaneous estimands).
Call separately by survey year. No file readers or record preparation.
"""
import numpy as np


def design(scores, strata):
    """Taylor covariance; centre singleton strata at the grand stratum mean."""
    x = np.asarray(scores, dtype=float)
    strata = np.asarray(strata)
    if (x.ndim != 2 or strata.shape != (len(x),) or len(x) < 2
            or not np.isfinite(x).all() or strata.dtype.kind not in "iuf"
            or not np.isfinite(strata).all()):
        raise ValueError("Expected finite unit-by-month scores and numeric strata.")
    _, group, size = np.unique(strata, return_inverse=True, return_counts=True)
    totals = np.zeros((len(size), x.shape[1]))
    np.add.at(totals, group, x)
    n = size[group]
    u = x - totals[group] / n[:, None]
    multi = n > 1
    u[multi] *= np.sqrt(n[multi] / (n[multi] - 1))[:, None]
    u[~multi] = x[~multi] - x.sum(axis=0) / len(size)
    return u.T @ u


def rate_scores(cases, denominator, *, fixed):
    """Linearisation at the survey totals; keep the case/volume covariance."""
    c = np.asarray(cases, dtype=float)
    h = np.asarray(denominator, dtype=float)
    if c.ndim != 2 or not np.isfinite(c).all() or (c < 0).any():
        raise ValueError("Invalid weighted case contributions.")
    if not np.isfinite(h).all():
        raise ValueError("Invalid denominator.")
    if fixed:
        if h.shape != (c.shape[1],) or (h <= 0).any():
            raise ValueError("Provide a positive population for every month.")
        return 1e5 * c / h
    if h.shape != c.shape or (h < 0).any() or (c > h + 1e-7).any():
        raise ValueError("Use aligned case and all-encounter matrices.")
    total = h.sum(axis=0)
    if (total <= 0).any():
        raise ValueError("Nonpositive all-encounter total.")
    return (c - h * (c.sum(axis=0) / total)) * (1e5 / total)


def rate_covariance(cases, denominator, strata, *, fixed):
    return design(rate_scores(cases, denominator, fixed=fixed), strata)


def from_count_covariance(cases, denominators, covariance, *, fixed):
    """Delta method for precomputed joint totals ordered [C1..Cm,H1..Hm].

    For a fixed population pass only the m-by-m case-count block.
    """
    c = np.asarray(cases, dtype=float)
    h = np.asarray(denominators, dtype=float)
    v = np.asarray(covariance, dtype=float)
    if (c.ndim != 1 or c.shape != h.shape or (h <= 0).any() or (c < 0).any()
            or not np.isfinite(c).all() or not np.isfinite(h).all()):
        raise ValueError("Misaligned totals or invalid denominator.")
    jac = np.diag(1e5 / h)
    if not fixed:
        jac = np.column_stack((jac, np.diag(-1e5 * c / h**2)))
    if (v.shape != (jac.shape[1], jac.shape[1]) or not np.isfinite(v).all()
            or not np.allclose(v, v.T)):
        raise ValueError("Check covariance dimensions, order and symmetry.")
    return jac @ v @ jac.T


def year_blocks(blocks, *, expected_sizes=None):
    """Combine ordered, independent survey years for a joint analysis.

    Supply blocks in chronological order. For March 2020 to December 2023,
    pass expected_sizes=(10, 12, 12, 12) to check the number of months per year.
    A zero variance for one month is allowed, but not an entirely absent
    survey variance. Use forecast paths alone for forecast-only intervals.
    """
    years = []
    for i, block in enumerate(blocks, start=1):
        # Snapshot each block once, even if a generator reuses its buffer.
        b = np.array(block, dtype=float, copy=True)
        if (b.ndim != 2 or not b.size or b.shape[0] != b.shape[1]
                or not np.isfinite(b).all() or not np.allclose(b, b.T)
                or (b.diagonal() < 0).any()):
            raise ValueError(f"Invalid annual covariance block {i}.")
        years.append(b)

    if not years:
        raise ValueError("At least one annual covariance block is required.")
    sizes = tuple(len(b) for b in years)
    if expected_sizes is not None and sizes != tuple(expected_sizes):
        raise ValueError(f"Unexpected annual covariance block sizes: {sizes}.")
    if not any(b.diagonal().any() for b in years):
        raise ValueError("All survey variances are zero. Check the joint analysis inputs.")

    n = sum(sizes)
    v = np.zeros((n, n))
    start = 0
    for b in years:
        end = start + len(b)
        v[start:end, start:end] = b
        start = end
    return v
