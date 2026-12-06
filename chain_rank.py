"""Choose chain endpoints and complete the all-ones correction over F_2."""


def pair_key(first, second):
    """Canonical key for two unordered pairs of left vertices."""
    return tuple(sorted((tuple(sorted(first)), tuple(sorted(second)))))


def chain_correction(m, unit_pairs):
    """Return a left order and a correction of rank at most m-4 for m >= 5.

    Left labels are 0,...,m-1. Each item in unit_pairs gives two disjoint
    pairs with off-diagonal constant one at the chosen right anchor.
    Unlisted pairs have constant zero. Bit j of a row encodes column j.
    """
    if type(m) is not int or m < 5:
        raise ValueError("at least five left vertices are required")
    units = set()
    for first, second in unit_pairs:
        first, second = tuple(first), tuple(second)
        vertices = first + second
        if (len(first) != 2 or len(second) != 2
                or any(type(v) is not int or not 0 <= v < m for v in vertices)
                or len(set(vertices)) != 4):
            raise ValueError("each entry must give two disjoint pairs of left vertices")
        units.add(pair_key(first, second))
    r = m - 2
    if not units:
        return list(range(m)), [0] * r
    left_end, right_end = min(units)
    endpoints = set(left_end + right_end)
    order = [*left_end, *(v for v in range(m) if v not in endpoints), *right_end]
    pairs = list(zip(order, order[1:]))
    rows = [0] * r
    for i in range(1, r):
        for j in range(i):
            if pair_key(pairs[i + 1], pairs[j]) in units:
                rows[i] |= 1 << j
    # The last row starts with one. Only the first bit of row 1 is prescribed.
    if rows[1] & 1:
        rows[1] = rows[-1]
    return order, rows
