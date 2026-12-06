# Parity genus of K(4,n)

Companion code for *A sharp rank obstruction for independently even drawings of K(4,n)*. The manuscript proves the orientable and Euler parity-genus formulas. The Python programs construct witnesses and check the algebra underlying the proof.

## Run

Python 3.10 or later, standard library only. Run these commands from the repository root.

```sh
python -m unittest discover -v
python k4n.py 7
python k4n.py 7 --handles 2 > obstruction.json
python k4n.py 7 --handles 2 --verify obstruction.json
python k4n.py 7 --handles 3 > embedding.json
python k4n.py 7 --handles 3 --verify embedding.json
```

The first numerical example returns orientable parity genus 3 and Euler parity genus 5. On the exact input `K(4,n)`, an embedding witness lists the neighbors of each vertex in cyclic order. Its verifier traverses directed edges to count faces and compute the genus. An obstruction witness lists the two sides of a `K(4,2h+3)` subgraph for the requested handle budget `h`. The theorem in the manuscript proves the soundness of these negative witnesses. Left labels are 0 through 3. Right labels are 4 through n+3. The four isolated vertices at n=0 have genus zero.

## Algebra and general host graphs

- `parity_rank.obstruction_minor(T,B,C,U)` accepts the four square blocks of the matrix in the rank lemma. Bit j of each row is its column j. The function checks the two tournament identities and the constant off-diagonal entries of C, then returns row and column indices for a nonsingular minor of order q−1, where q is the order of a block. The returned indices refer to the original matrix.
- `subdivision.verifies_subdivision(neighbors,h,left,right,paths)` checks a supplied subdivision of `K(4,2h+3)` in an arbitrary simple undirected graph in adjacency-list format. `paths[i][j]` lists the vertices of the path from `left[i]` to `right[j]`. A valid witness implies orientable parity genus greater than h. A rejected witness leaves the host graph undecided.

## Reproducible checks

The ten tests use fixed seeds where sampling is involved.

- Exhaust all 512 and 65,536 bilinear forms on the even-coordinate subspaces for n=4 and n=5. Exactly 16 and 32, respectively, vanish on pairs with disjoint two-element supports. Compare them with the complete lists of diagonal-weight restrictions. Compute the rank of the disjoint-support equations for n from 4 through 12.
- Enumerate all 3,970 binary matrices of size 6 by 6 of rank zero or one and exclude each one from the hypotheses of the block lemma. Extract and independently check minors for 288 further block matrices of orders q=3 through 20.
- Recover the mod-two intersection form directly from a spanning tree and the cyclic orders in 52 orientable embeddings. Compare its rank to twice the genus obtained by tracing faces. Form all four proof blocks from the fundamental cycles and check the extracted minors.
- Check the explicit rotations for n from 0 through 256 and for n=1024, test genus thresholds and corrupted certificates, and check a subdivided `K(4,7)` in a larger host.

The finite checks are reproducible diagnostics. The argument for all n is in the manuscript.
