# Part 2: Theory 

**Graph:** V = 1, E = 1, edge list: 1-1 (self-loop)

 Degrees and adjacency matrix

- Degree of vertex 1: d1 = 2 (both ends of the loop meet here)

Adjacency matrix A:
```
[[2.]]
```

##  Normalized Laplacian

L_ij = delta_ij - A_ij / sqrt(d_i d_j)

L_11 = 1 - A_11 / sqrt(d_1 d_1) = 1 - 2/2 = 0

```
[[0.]]
```

## : Eigenvalues and Tr L+

det(L - lambda I) = 0 - lambda = 0, so lambda_1 = 0

Eigenvalues from NumPy:
```
[0.]
```

There is no non-zero eigenvalue, so the sum is empty: Tr L+ = 0

##: Independent loops

Loops = E - V + 1 = 1 - 1 + 1 = 1

##: Contraction factor

g = (3/E^2) [Tr L+ + Loops/3 - 1/6]

g = (3/1^2) [0 + 1/3 - 1/6]

g = 3 x (1/6)

**g = 0.5000**

## Cross-check: ideal ring vs ideal linear chain (same N)

This is an extra check, using the unnormalized Laplacian of the bead graph (b = 1).

| N | Rg^2 ring | Rg^2 linear | g |
|---|---|---|---|
| 54 | 4.4985 | 8.9969 | 0.5000 |
| 108 | 8.9992 | 17.9985 | 0.5000 |
| 216 | 17.9996 | 35.9992 | 0.5000 |

## Physical meaning

g = 0.5 means the mean-square radius of gyration of an ideal ring is half that of an
ideal linear chain with the same number of beads. Closing the ends forces the chain to
return to its start, so the beads stay closer to the centre of mass (a more compact molecule).
