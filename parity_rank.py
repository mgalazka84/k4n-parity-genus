"""Construct checkable minors over F_2. Bit j of a row is its column j."""


def restrict(rows, row_ids, col_ids):
    result = []
    for row_id in row_ids:
        value = 0
        for position, col_id in enumerate(col_ids):
            value |= ((rows[row_id] >> col_id) & 1) << position
        result.append(value)
    return result


def pivot_minor(rows, width, target):
    """Return original row/column indices of a nonsingular target-size minor."""
    work = list(rows)
    row_ids = list(range(len(rows)))
    cols = []
    for col in range(width):
        rank = len(cols)
        if rank == target:
            break
        pivot = next((i for i in range(rank, len(work)) if work[i] >> col & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
        for i in range(rank + 1, len(work)):
            if (work[i] >> col) & 1:
                work[i] ^= work[rank]
        cols.append(col)
    if len(cols) < target:
        raise ValueError("requested minor exceeds the matrix rank")
    return row_ids[:target], cols


def checked_blocks(t, b, c, u):
    q = len(t)
    if q < 1 or any(len(block) != q for block in (b, c, u)):
        raise ValueError("four square blocks of the same positive order are required")
    if any(type(row) is not int or row < 0 or row >= 1 << q
           for block in (t, b, c, u) for row in block):
        raise ValueError("each row must encode q binary entries")
    off_diagonal = (c[0] >> 1) & 1
    for i in range(q):
        for j in range(i):
            for block in (t, u):
                if ((block[i] >> j) ^ (block[j] >> i)) & 1 != 1:
                    raise ValueError("a diagonal block violates tournament parity")
            if ((c[i] >> j) & 1) != off_diagonal or ((c[j] >> i) & 1) != off_diagonal:
                raise ValueError("the lower-left block violates disjoint-pair parity")
    return [t[i] | (b[i] << q) for i in range(q)] + [c[i] | (u[i] << q) for i in range(q)]


def obstruction_minor(t, b, c, u):
    """Exhibit a nonsingular (q-1)-minor for a matrix satisfying the rank lemma."""
    rows = checked_blocks(t, b, c, u)
    return pivot_minor(rows, 2 * len(t), len(t) - 1)
