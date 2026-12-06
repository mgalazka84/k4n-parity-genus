"""Cross-check the intersection matrices on actual orientable cellular embeddings."""

import random
import unittest

from k4n import genus_from_rotation, rotation_system
from parity_rank import checked_blocks, obstruction_minor, restrict
from test_k4n import binary_rank


def fundamental_intersections(rotations, left_count=4):
    """Contract the double-star tree by tracing the boundary of its ribbon."""
    n = len(rotations) - left_count
    q = n - 1
    # The first vertex of each part is the center of a star. Every edge
    # with both endpoints outside those centers labels a fundamental cycle.
    edge_count = (left_count - 1) * q
    occurrences = [[] for _ in range(edge_count)]
    previous, vertex = 0, left_count
    tree_darts = set()
    position = 0
    while (previous, vertex) not in tree_darts:
        tree_darts.add((previous, vertex))
        neighbors = rotations[vertex]
        start = neighbors.index(previous)
        for step in range(1, len(neighbors) + 1):
            nxt = neighbors[(start + step) % len(neighbors)]
            left, right = sorted((vertex, nxt))
            if left == 0 or right == left_count:
                previous, vertex = vertex, nxt
                break
            edge = (left - 1) * q + right - left_count - 1
            occurrences[edge].append(position)
            position += 1
    if len(tree_darts) != 2 * (n + left_count - 1) or any(len(p) != 2 for p in occurrences):
        raise AssertionError("incorrect boundary tour of spanning tree")
    rows = []
    for first, last in occurrences:
        row = 0
        for edge, (a, b) in enumerate(occurrences):
            if (first < a < last) != (first < b < last):
                row |= 1 << edge
        rows.append(row)
    return rows


def pairings(row_chains, column_chains, form):
    rows = []
    for chain in row_chains:
        image = 0
        for i in chain:
            image ^= form[i]
        row = 0
        for j, other in enumerate(column_chains):
            if sum((image >> k) & 1 for k in other) % 2:
                row |= 1 << j
        rows.append(row)
    return rows


class SurfaceMatrices(unittest.TestCase):
    def test_intersections_from_facial_rotations(self):
        rng = random.Random(241)
        for n in range(4, 17):
            q = n - 1
            x = [(j,) for j in range(q)]
            y = [(j, q + j) for j in range(q)]
            z = [(q + j, 2 * q + j) for j in range(q)]
            for variant in range(4):
                rotation = rotation_system(n)
                if variant:
                    for neighbors in rotation:
                        rng.shuffle(neighbors)
                form = fundamental_intersections(rotation)
                self.assertEqual(binary_rank(form), 2 * genus_from_rotation(n, rotation))
                blocks = [pairings(a, b, form) for a, b in ((y,x),(y,y),(z,x),(z,y))]
                matrix = checked_blocks(*blocks)
                row_ids, col_ids = obstruction_minor(*blocks)
                self.assertEqual(binary_rank(restrict(matrix, row_ids, col_ids)), n - 2)
                self.assertLessEqual(binary_rank(matrix), binary_rank(form))


if __name__ == "__main__":
    unittest.main()
