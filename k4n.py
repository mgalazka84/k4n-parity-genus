"""Generate and verify certificates for the orientable parity genus of K(4,n)."""

import argparse
import json
from pathlib import Path


def natural(value, name):
    if type(value) is not int or value < 0:
        raise ValueError(f"{name} must be a nonnegative integer")


def genera(n):
    natural(n, "n")
    return max(0, (n - 1) // 2), max(0, n - 2)


def rotation_system(n):
    """List neighbors in cyclic order. Left vertices are 0,1,2,3."""
    natural(n, "n")
    left = list(range(4))
    right = list(range(4, n + 4))
    return ([right.copy() if i % 2 == 0 else right[::-1] for i in left]
            + [left.copy() if j % 2 == 0 else left[::-1] for j in range(n)])


def genus_from_rotation(n, rotations):
    """Validate labels, trace all facial boundary walks, and use Euler's formula."""
    natural(n, "n")
    if not isinstance(rotations, list) or len(rotations) != n + 4:
        raise ValueError("one cyclic list is required for every vertex")
    left = set(range(4))
    right = set(range(4, n + 4))
    successor = {}
    for vertex, neighbors in enumerate(rotations):
        expected = right if vertex < 4 else left
        if (not isinstance(neighbors, list) or len(neighbors) != len(expected)
                or any(type(v) is not int for v in neighbors)
                or set(neighbors) != expected):
            raise ValueError(f"invalid cyclic neighbor list at vertex {vertex}")
        for index, previous in enumerate(neighbors):
            following = neighbors[(index + 1) % len(neighbors)]
            successor[previous, vertex] = (vertex, following)
    if n == 0:
        return 0  # Four isolated vertices embed on the sphere.
    visited = set()
    faces = 0
    for dart in successor:
        if dart in visited:
            continue
        faces += 1
        current = dart
        while current not in visited:
            visited.add(current)
            current = successor[current]
        if current != dart:
            raise ValueError("invalid face permutation")
    twice_genus = 2 - (n + 4 - 4 * n + faces)
    if twice_genus < 0 or twice_genus % 2:
        raise ValueError("inconsistent Euler characteristic")
    return twice_genus // 2


def certificate(n, handles):
    natural(handles, "handles")
    orientable, _ = genera(n)
    if orientable <= handles:
        return {"kind": "embedding", "rotation": rotation_system(n)}
    size = 2 * handles + 3
    return {"kind": "obstruction", "left": list(range(4)),
            "right": list(range(4, 4 + size))}


def verifies(n, handles, witness):
    """Verify against the supplied instance; the witness cannot change n or h."""
    natural(n, "n")
    natural(handles, "handles")
    if not isinstance(witness, dict):
        return False
    if witness.get("kind") == "embedding":
        try:
            return genus_from_rotation(n, witness.get("rotation")) <= handles
        except ValueError:
            return False
    if witness.get("kind") != "obstruction":
        return False
    left, right = witness.get("left"), witness.get("right")
    if not isinstance(left, list) or not isinstance(right, list):
        return False
    if len(left) != 4 or len(right) != 2 * handles + 3:
        return False
    if any(type(v) is not int for v in left + right):
        return False
    return (set(left) == set(range(4)) and len(set(right)) == len(right)
            and all(4 <= v < n + 4 for v in right))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, help="size of the other vertex class")
    parser.add_argument("--handles", type=int, help="orientable handle budget")
    parser.add_argument("--verify", type=Path, help="verify a JSON witness from this file")
    args = parser.parse_args()
    try:
        g, e = genera(args.n)
        if args.verify is not None:
            if args.handles is None:
                parser.error("--verify needs --handles")
            witness = json.loads(args.verify.read_text(encoding="utf-8"))
            ok = verifies(args.n, args.handles, witness)
            print("valid" if ok else "invalid")
            return 0 if ok else 1
        if args.handles is None:
            print(json.dumps({"n": args.n, "orientable_parity_genus": g,
                              "euler_parity_genus": e}))
        else:
            print(json.dumps(certificate(args.n, args.handles)))
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
