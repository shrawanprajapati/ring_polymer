import math
import os

bond_length = 0.97
N_values = [54, 108, 216]

for N in N_values:

    # Radius that gives the required distance between neighbouring beads
    R = bond_length / (2 * math.sin(math.pi / N))

    # Large periodic simulation box
    L = 4 * R + 10

    folder = f"Ring_N{N}"
    os.makedirs(folder, exist_ok=True)

    filename = os.path.join(folder, "data.lmp")

    with open(filename, "w") as f:

        f.write(f"Ring polymer with N = {N} beads\n\n")

        f.write(f"{N} atoms\n")
        f.write(f"{N} bonds\n\n")

        f.write("1 atom types\n")
        f.write("1 bond types\n\n")

        f.write(f"{-L/2:.6f} {L/2:.6f} xlo xhi\n")
        f.write(f"{-L/2:.6f} {L/2:.6f} ylo yhi\n")
        f.write(f"{-L/2:.6f} {L/2:.6f} zlo zhi\n\n")

        f.write("Masses\n\n")
        f.write("1 1.0\n\n")

        f.write("Atoms # bond\n\n")

        # Generate beads on a circle
        for i in range(N):
            theta = 2 * math.pi * i / N

            x = R * math.cos(theta)
            y = R * math.sin(theta)
            z = 0.0

            f.write(
                f"{i+1} 1 1 "
                f"{x:.6f} {y:.6f} {z:.6f}\n"
            )

        f.write("\nBonds\n\n")

        # Connect consecutive beads
        for i in range(1, N):
            f.write(f"{i} 1 {i} {i+1}\n")

        # Close the ring: last bead to first bead
        f.write(f"{N} 1 {N} 1\n")

    print(f"Generated {filename}")

print("\nAll ring data files generated successfully!")