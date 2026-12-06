"""Independent checks of the rank correction for longer left-vertex chains."""

import itertools
import random
import unittest

from chain_rank import chain_correction, pair_key
from parity_rank import obstruction_minor, restrict
from test_k4n import binary_rank
from test_rotations import fundamental_intersections, pairings


def disjoint_pairs(m):
    pairs = list(itertools.combinations(range(m), 2))
    return [(p, s) for p, s in itertools.combinations(pairs, 2)
            if set(p).isdisjoint(s)]


def left_pair_cycles(pair, q):
    return [tuple((left - 1) * q + i for left in pair if left != 0)
            for i in range(q)]


class ChainRanks(unittest.TestCase):
    def test_all_anchor_constants_on_five_vertices(self):
        keys = disjoint_pairs(5)
        self.assertEqual(len(keys), 15)
        for mask in range(1 << len(keys)):
            units = {key for i, key in enumerate(keys) if mask >> i & 1}
            order, rows = chain_correction(5, units)
            pairs = list(zip(order, order[1:]))
            self.assertEqual(sorted(order), list(range(5)))
            self.assertLessEqual(binary_rank(rows), 1)
            for i in range(3):
                for j in range(i):
                    self.assertEqual((rows[i] >> j) & 1,
                                     pair_key(pairs[i+1], pairs[j]) in units)

    def test_general_chain_on_rotation_systems(self):
        rng = random.Random(926)
        for m in range(5, 9):
            keys = disjoint_pairs(m)
            for n in range(m, m + 3):
                q, r = n - 1, m - 2
                for shuffled in (False, True):
                    rotation = [list(range(m, m+n)) for _ in range(m)]
                    rotation += [list(range(m)) for _ in range(n)]
                    for i, row in enumerate(rotation):
                        if shuffled:
                            rng.shuffle(row)
                        elif (i if i < m else i-m) % 2:
                            row.reverse()
                    form = fundamental_intersections(rotation, m)
                    chains = {p: left_pair_cycles(p, q)
                              for p in itertools.combinations(range(m), 2)}
                    units = {pair_key(p, s) for p, s in keys
                             if pairings(chains[p][:1], chains[s][1:2], form)[0]}
                    order, correction = chain_correction(m, units)
                    self.assertLessEqual(binary_rank(correction), r - 2)
                    path = [chains[tuple(sorted(pair))] for pair in zip(order, order[1:])]
                    matrix, shifted = [0] * (q*r), [0] * (q*r)
                    for i in range(r):
                        for j in range(r):
                            block = pairings(path[i+1], path[j], form)
                            flip = ((1 << q) - 1) if correction[i] >> j & 1 else 0
                            for k, row in enumerate(block):
                                matrix[i*q+k] |= row << (j*q)
                                shifted[i*q+k] |= (row ^ flip) << (j*q)
                                if i > j:
                                    self.assertEqual((row ^ flip) & ~(1 << k), 0)
                                if i == j:
                                    for ell in range(k):
                                        self.assertNotEqual(row >> ell & 1, block[ell] >> k & 1)
                    target = (r*(q-1)+1) // 2
                    self.assertGreaterEqual(binary_rank(shifted), target)
                    self.assertGreaterEqual(binary_rank(matrix), target - (r-2))
                    self.assertLessEqual(binary_rank(matrix), binary_rank(form))

    def test_small_block_orders(self):
        self.assertEqual(obstruction_minor([0], [1], [1], [0]), ([], []))
        tournaments = [[a, b] for a in range(4) for b in range(4)
                       if ((a >> 1) ^ b) & 1]
        for t, u in itertools.product(tournaments, repeat=2):
            for x, y in itertools.product(range(4), repeat=2):
                if ((x >> 1) ^ y) & 1:
                    continue
                b = [0, 3]
                rows = [t[i] | b[i] << 2 for i in range(2)]
                rows += [c | u[i] << 2 for i, c in enumerate([x, y])]
                row_ids, col_ids = obstruction_minor(t, b, [x, y], u)
                self.assertEqual(binary_rank(restrict(rows, row_ids, col_ids)), 1)


if __name__ == "__main__":
    unittest.main()
