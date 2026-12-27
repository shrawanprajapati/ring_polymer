import os
import numpy as np

# ---------- Input: graph of our molecule ----------
V = 1                  # number of vertices
edges = [(1, 1)]       # edge list (self-loop)
E = len(edges)

lines = []
def write(text=""):
    lines.append(text)

def block(M):          # print a matrix as a code block
    write("```")
    write(np.array2string(M, precision=4))
    write("```")

write("# Part 2: Theory ")
write()
write(f"**Graph:** V = {V}, E = {E}, edge list: 1-1 (self-loop)")

# ---------- Step 1: adjacency matrix and degree ----------
A = np.zeros((V, V))
for i, j in edges:
    A[i-1, j-1] += 1
    A[j-1, i-1] += 1   # for a self-loop this makes A11 = 2
d = A.sum(axis=1)      # degree = row sum of A

write("\n Degrees and adjacency matrix\n")
for i in range(V):
    write(f"- Degree of vertex {i+1}: d{i+1} = {int(d[i])} (both ends of the loop meet here)")
write("\nAdjacency matrix A:")
block(A)

# ---------- Step 2: normalized Laplacian ----------
L = np.eye(V) - A / np.sqrt(np.outer(d, d))

write("\n##  Normalized Laplacian\n")
write("L_ij = delta_ij - A_ij / sqrt(d_i d_j)\n")
write(f"L_11 = 1 - A_11 / sqrt(d_1 d_1) = 1 - {int(A[0,0])}/{int(d[0])} = {L[0,0]:.0f}\n")
block(L)

# ---------- Step 3: eigenvalues and Tr L+ ----------
eig = np.linalg.eigvalsh(L)
nonzero = eig[np.abs(eig) > 1e-10]      # skip zero eigenvalues
trace_plus = np.sum(1.0 / nonzero)

write("\n## : Eigenvalues and Tr L+\n")
write("det(L - lambda I) = 0 - lambda = 0, so lambda_1 = 0\n")
write("Eigenvalues from NumPy:")
block(eig)
write(f"\nThere is no non-zero eigenvalue, so the sum is empty: Tr L+ = {trace_plus:.0f}")

# ---------- Step 4: loops ----------
loops = E - V + 1
write("\n##: Independent loops\n")
write(f"Loops = E - V + 1 = {E} - {V} + 1 = {loops}")

# ---------- Step 5: contraction factor ----------
g = (3 / E**2) * (trace_plus + loops/3 - 1/6)

write("\n##: Contraction factor\n")
write("g = (3/E^2) [Tr L+ + Loops/3 - 1/6]\n")
write(f"g = (3/{E}^2) [{trace_plus:.0f} + {loops}/3 - 1/6]\n")
write("g = 3 x (1/6)\n")
write(f"**g = {g:.4f}**")

# ---------- Cross-check with a bead-by-bead random walk ----------
# <Rg^2> = (b^2/N) * sum(1/mu), mu = non-zero eigenvalues of L = D - A of the bead graph
def rg2(N, ring):
    A_b = np.zeros((N, N))
    for k in range(N - 1):
        A_b[k, k+1] = A_b[k+1, k] = 1
    if ring:
        A_b[0, N-1] = A_b[N-1, 0] = 1   # join the two ends
    mu = np.linalg.eigvalsh(np.diag(A_b.sum(axis=1)) - A_b)
    return np.sum(1.0 / mu[1:]) / N     # b = 1; mu[0] is the zero eigenvalue

write("\n## Cross-check: ideal ring vs ideal linear chain (same N)\n")
write("This is an extra check, using the unnormalized Laplacian of the bead graph (b = 1).\n")
write("| N | Rg^2 ring | Rg^2 linear | g |")
write("|---|---|---|---|")
for N in (54, 108, 216):
    r, l = rg2(N, True), rg2(N, False)
    write(f"| {N} | {r:.4f} | {l:.4f} | {r/l:.4f} |")

write("\n## Physical meaning\n")
write("g = 0.5 means the mean-square radius of gyration of an ideal ring is half that of an")
write("ideal linear chain with the same number of beads. Closing the ends forces the chain to")
write("return to its start, so the beads stay closer to the centre of mass (a more compact molecule).")

# ---------- Save ----------
folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
os.makedirs(folder, exist_ok=True)
path = os.path.join(folder, "part2_theory_result.md")
with open(path, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\n".join(lines))
print("\nSaved to:", path)
