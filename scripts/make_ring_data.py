import argparse
import math
from pathlib import Path

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--N", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bond-len", type=float, default=0.97)
    args = parser.parse_args()

    N = args.N
    radius = (N * args.bond_len) / (2.0 * math.pi)
    box_half = max(15.0, radius * 2.5)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as f:
        f.write("LAMMPS ring polymer data file\n\n")
        f.write(f"{N} atoms\n")
        f.write(f"{N} bonds\n\n")
        f.write("1 atom types\n")
        f.write("1 bond types\n\n")
        f.write(f"{-box_half:.4f} {box_half:.4f} xlo xhi\n")
        f.write(f"{-box_half:.4f} {box_half:.4f} ylo yhi\n")
        f.write(f"{-box_half:.4f} {box_half:.4f} zlo zhi\n\n")
        f.write("Masses\n\n1 1.0\n\n")
        f.write("Atoms # bond\n\n")
        for i in range(N):
            theta = 2.0 * math.pi * i / N
            x = radius * math.cos(theta)
            y = radius * math.sin(theta)
            f.write(f"{i+1} 1 1 {x:.6f} {y:.6f} 0.0\n")
        f.write("\nBonds\n\n")
        for i in range(N):
            j = (i + 1) % N
            f.write(f"{i+1} 1 {i+1} {j+1}\n")

if __name__ == "__main__":
    main()
