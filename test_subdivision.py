import unittest

from subdivision import verifies_subdivision


class SubdivisionWitness(unittest.TestCase):
    def test_subdivided_k47(self):
        left, right = list(range(4)), list(range(4, 11))
        neighbors = [set() for _ in range(11 + 28)]
        paths = []
        for i in left:
            row = []
            for j, v in enumerate(right):
                mid = 11 + 7 * i + j
                path = [i, mid, v]
                for a, b in zip(path, path[1:]):
                    neighbors[a].add(b)
                    neighbors[b].add(a)
                row.append(path)
            paths.append(row)
        # Supply extra edges, so a rejection of a reused internal vertex
        # cannot be explained by a missing adjacency on the changed path.
        neighbors[11].add(5)
        neighbors[5].add(11)
        host = [sorted(row) for row in neighbors]
        self.assertTrue(verifies_subdivision(host, 2, left, right, paths))
        self.assertFalse(verifies_subdivision(host, 3, left, right, paths))
        paths[0][1] = [0, 11, 5]
        self.assertFalse(verifies_subdivision(host, 2, left, right, paths))
        paths[0][1] = [0, 5]
        self.assertFalse(verifies_subdivision(host, 2, left, right, paths))


if __name__ == "__main__":
    unittest.main()
