"""Reproducible checks for the algebraic proof and the graph certificates."""

import itertools
import random
import unittest

from k4n import certificate, genera, genus_from_rotation, rotation_system, verifies
from parity_rank import checked_blocks, obstruction_minor, restrict


def binary_rank(rows):
    """Independent elimination with highest-bit pivots, without row permutations."""
    basis = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def disjoint_equations(n):
    q = n - 1
    pairs = list(itertools.combinations(range(n), 2))
    star = {pair: sum(1 << (v - 1) for v in pair if v) for pair in pairs}
    equations = []
    for left in pairs:
        for right in pairs:
            if len(set(left + right)) == 4:
                equations.append(sum(star[right] << (i * q)
                                     for i in range(q) if star[left] >> i & 1))
    return equations


def weighted_form(n, weights):
    q = n - 1
    entries = 0
    for i in range(q):
        for j in range(q):
            diagonal = ((weights >> (i + 1)) & 1) if i == j else 0
            entries |= ((weights & 1) ^ diagonal) << (i * q + j)
    return entries


def tournament(q, rng):
    rows = [rng.randrange(2) << i for i in range(q)]
    for i in range(q):
        for j in range(i):
            if rng.randrange(2):
                rows[i] |= 1 << j
            else:
                rows[j] |= 1 << i
    return rows


class ParityForms(unittest.TestCase):
    def test_all_bilinear_forms_n4_n5(self):
        for n in (4, 5):
            q = n - 1
            equations = disjoint_equations(n)
            accepted = {a for a in range(1 << (q * q))
                        if all((a & eq).bit_count() % 2 == 0 for eq in equations)}
            expected = {weighted_form(n, d) for d in range(1 << n)}
            self.assertEqual(len(expected), 1 << n)
            self.assertEqual(accepted, expected)

    def test_disjoint_equation_rank(self):
        for n in range(4, 13):
            self.assertEqual(binary_rank(disjoint_equations(n)), (n - 1) ** 2 - n)

    def test_exclude_all_six_by_six_matrices_of_rank_at_most_one(self):
        # Each nonzero rank-one matrix over F_2 is a unique outer product uv^t.
        # This predicate is written from the entry conditions, independently of
        # the validator and the minor generator in parity_rank.py.
        def admissible(rows):
            def entry(i, j):
                return (rows[i] >> j) & 1
            for offset in (0, 3):
                for i, j in itertools.combinations(range(3), 2):
                    if entry(offset+i, offset+j) == entry(offset+j, offset+i):
                        return False
            return len({entry(3+i, j) for i in range(3)
                        for j in range(3) if i != j}) == 1

        self.assertFalse(admissible([0] * 6))
        count = 1
        for u in range(1, 64):
            for v in range(1, 64):
                rows = [v if (u >> i) & 1 else 0 for i in range(6)]
                self.assertFalse(admissible(rows))
                count += 1
        self.assertEqual(count, 3970)

    def test_certified_minors(self):
        rng = random.Random(20261206)
        for q in range(3, 21):
            for trial in range(16):
                t, u = tournament(q, rng), tournament(q, rng)
                b = [rng.getrandbits(q) for _ in range(q)]
                off = trial % 2
                diag_flips = ((1 << q) - 1 if trial in (0, 1)
                              else rng.getrandbits(q))
                c = [(((1 << q) - 1) if off else 0) ^ (diag_flips & (1 << i))
                     for i in range(q)]
                all_rows = checked_blocks(t, b, c, u)
                selected_rows, selected_cols = obstruction_minor(t, b, c, u)
                minor = restrict(all_rows, selected_rows, selected_cols)
                self.assertEqual(len(minor), q - 1)
                self.assertEqual(binary_rank(minor), q - 1)

    def test_invalid_blocks_are_rejected(self):
        q = 3
        t = [0, 1, 3]
        z = [0] * q
        with self.assertRaises(ValueError):
            obstruction_minor(t, z, [2, 0, 0], t)
        with self.assertRaises(ValueError):
            obstruction_minor(z, z, z, t)


class GraphCertificates(unittest.TestCase):
    def test_rotations_against_face_count(self):
        for n in [*range(257), 1024]:
            g, _ = genera(n)
            self.assertEqual(genus_from_rotation(n, rotation_system(n)), g)

    def test_thresholds(self):
        for n in range(65):
            g, e = genera(n)
            self.assertEqual(e, max(0, n - 2))
            for handles in {0, max(0, g-1), g, g+1}:
                witness = certificate(n, handles)
                self.assertEqual(witness["kind"],
                                 "embedding" if g <= handles else "obstruction")
                self.assertTrue(verifies(n, handles, witness))

    def test_invalid_witnesses(self):
        self.assertFalse(verifies(7, 2, {"kind":"embedding", "rotation":rotation_system(7)}))
        self.assertFalse(verifies(7, 2, {"kind":"embedding", "rotation":None}))
        bad_rotation = rotation_system(7)
        bad_rotation[0][1] = bad_rotation[0][0]
        self.assertFalse(verifies(7, 3, {"kind":"embedding", "rotation":bad_rotation}))
        for invalid_right in ([4] * 7, list(range(5, 12)), [4, 5, 6, 7, 8, 9, True]):
            self.assertFalse(verifies(7, 2, {"kind":"obstruction", "left":[0,1,2,3],
                                             "right":invalid_right}))
        for value in (-1, 1.0, True):
            with self.assertRaises(ValueError):
                genera(value)


if __name__ == "__main__":
    unittest.main()
