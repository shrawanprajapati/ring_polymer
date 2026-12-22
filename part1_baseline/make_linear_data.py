import math

def write_linear_data(N, filename, bond_len=0.97, box_L=250.0):
    coords = []
    x, y, z = 0.0, 0.0, 0.0
    dx = math.sqrt(bond_len**2 - 0.15**2)
    for i in range(N):
        coords.append((x, y, z))
        x += dx
        y = 0.15 if (i % 2 == 0) else -0.15

    cx = sum(p[0] for p in coords) / N
    cy = sum(p[1] for p in coords) / N
    cz = sum(p[2] for p in coords) / N
    coords = [(x - cx, y - cy, z - cz) for (x, y, z) in coords]

    half = box_L / 2.0
    nbonds = N - 1
    with open(filename, "w") as f:
        f.write(f"LAMMPS linear Kremer-Grest data file N={N}\n\n")
        f.write(f"{N} atoms\n")
        f.write(f"{nbonds} bonds\n\n")
        f.write("1 atom types\n")
        f.write("1 bond types\n\n")
        f.write(f"{-half:.4f} {half:.4f} xlo xhi\n")
        f.write(f"{-half:.4f} {half:.4f} ylo yhi\n")
        f.write(f"{-half:.4f} {half:.4f} zlo zhi\n\n")
        f.write("Masses\n\n1 1.0\n\n")
        f.write("Atoms # bond\n\n")
        for i, (x, y, z) in enumerate(coords, start=1):
            f.write(f"{i} 1 1 {x:.6f} {y:.6f} {z:.6f}\n")
        f.write("\nBonds\n\n")
        for b in range(1, nbonds + 1):
            f.write(f"{b} 1 {b} {b+1}\n")

if __name__ == "__main__":
    for N in (54, 108, 216):
        write_linear_data(N, f"data_N{N}.data")
    print("Generated data_N54.data, data_N108.data, data_N216.data")
