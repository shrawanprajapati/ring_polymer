
import random
import math
import os

random.seed(42)

# Polymer chain sizes
N_values = [54, 108, 216]

for N in N_values:

    positions = [(0.0, 0.0, 0.0)]

    for i in range(1, N):

        for attempt in range(10000):

            theta = random.uniform(0, math.pi)
            phi = random.uniform(0, 2 * math.pi)

            x = positions[-1][0] + 0.97 * math.sin(theta) * math.cos(phi)
            y = positions[-1][1] + 0.97 * math.sin(theta) * math.sin(phi)
            z = positions[-1][2] + 0.97 * math.cos(theta)

            valid = True

            for px, py, pz in positions[:-1]:

                d = math.sqrt(
                    (x-px)**2 +
                    (y-py)**2 +
                    (z-pz)**2
                )

                if d < 0.85:
                    valid = False
                    break

            if valid:
                positions.append((x, y, z))
                break

        else:
            raise RuntimeError(
                f"Chain generation failed for N={N}, bead={i+1}"
            )

    # Create output folder
    folder = f"N{N}"
    os.makedirs(folder, exist_ok=True)

    filename = os.path.join(folder, "data.lmp")

    with open(filename, "w") as f:

        f.write(f"""Linear chain N={N}

{N} atoms
{N-1} bonds

1 atom types
1 bond types

-50 50 xlo xhi
-50 50 ylo yhi
-50 50 zlo zhi

Masses

1 1.0

Atoms # bond

""")

        for i, (x, y, z) in enumerate(positions, 1):
            f.write(
                f"{i} 1 1 {x:.6f} {y:.6f} {z:.6f}\n"
            )

        f.write("\nBonds\n\n")

        for i in range(1, N):
            f.write(f"{i} 1 {i} {i+1}\n")

    print(f"N={N}: data.lmp generated successfully")

print("\nAll linear polymer data files generated!")
