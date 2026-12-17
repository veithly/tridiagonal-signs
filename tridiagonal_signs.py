"""Exact negative inertia and cheap bounds for integer symmetric tridiagonals."""
from itertools import chain


def _matrix(diagonal, off):
    d, b = tuple(diagonal), tuple(off)
    if len(b) != max(0, len(d)-1):
        raise ValueError("expected one edge between successive rows")
    if any(type(x) is not int for x in chain(d, b)):
        raise TypeError("entries must be integers")
    return d, b


def negative_count(diagonal, off):
    """Number of strictly negative eigenvalues; arbitrary integer entries."""
    d, b = _matrix(diagonal, off)
    count = 0
    old, now, last = 0, 1, 1
    for j, x in enumerate(d):
        edge = b[j-1] if j else 0
        if edge == 0:
            # A zero coupling restarts the recurrence, even if the old
            # block ended at determinant zero.
            old, now, last = 0, 1, 1
        old, now = now, x*now - edge*edge*old
        if now:
            sign = 1 if now > 0 else -1
            count += sign != last
            last = sign
    return count


def bounds(diagonal, off, levels):
    """Bound negative inertia with small integers, no determinant growth.

    levels[j] > 0 is a candidate lower bound for the jth scalar pivot.
    """
    d, b = _matrix(diagonal, off)
    t = tuple(levels)
    if len(t) != len(d) or any(type(x) is not int or x <= 0 for x in t):
        raise ValueError("supply one positive integer pivot target per row")
    # Positive-definite comparison tridiagonal with pivots t. Replacing
    # each deficient diagonal by its comparison value costs one rank.
    high = sum((x-t[j])*(t[j-1] if j else 1) <
               (b[j-1]**2 if j else 0) for j, x in enumerate(d))
    # Greedy earliest-finishing witnesses of length one, two or three.
    low, start = 0, 0
    for j, x in enumerate(d):
        if j < start:
            continue
        if (x < 0 or
            (j > start and d[j-1]*x < b[j-1]**2) or
            (j >= start+2 and
             d[j-2]*d[j-1]*x < d[j-2]*b[j-1]**2 + x*b[j-2]**2)):
            low += 1
            start = j+2  # one unused row separates the negative directions
    return low, high
