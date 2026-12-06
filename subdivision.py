"""Verify a supplied subdivision that obstructs independently even drawings."""


def verifies_subdivision(neighbors, handles, left, right, paths):
    """The host is a simple undirected graph in adjacency-list representation.

    paths[i][j] runs from left[i] to right[j]. The witness proves that the
    orientable parity genus exceeds handles. Host vertex labels are 0,...,N-1.
    """
    if type(handles) is not int or handles < 0:
        return False
    if not all(isinstance(item, list) for item in (neighbors, left, right, paths)):
        return False
    if len(left) != 4 or len(right) != 2 * handles + 3 or len(paths) != 4:
        return False
    order = len(neighbors)

    def vertex(v):
        return type(v) is int and 0 <= v < order

    if not all(vertex(v) for v in left + right):
        return False
    occupied = set(left + right)
    if len(occupied) != len(left) + len(right):
        return False
    adjacent = []
    for v, row in enumerate(neighbors):
        if not isinstance(row, list) or not all(vertex(u) and u != v for u in row):
            return False
        adjacent.append(set(row))
        if len(adjacent[-1]) != len(row):
            return False
    if any(v not in adjacent[u] for v, row in enumerate(adjacent) for u in row):
        return False
    for i, row in enumerate(paths):
        if not isinstance(row, list) or len(row) != len(right):
            return False
        for j, path in enumerate(row):
            if (not isinstance(path, list) or len(path) < 2 or not all(vertex(v) for v in path)
                    or path[0] != left[i] or path[-1] != right[j]):
                return False
            if any(v not in adjacent[u] for u, v in zip(path, path[1:])):
                return False
            for internal in path[1:-1]:
                if internal in occupied:
                    return False
                occupied.add(internal)
    return True
