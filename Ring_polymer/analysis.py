
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os

# Polymer sizes and their folders
polymer_sizes = [54, 108, 216]

results = []

for N in polymer_sizes:

    filename = f"N{N}/rg2.dat"

    if not os.path.exists(filename):
        print(f"File not found: {filename}")
        continue

    # Read LAMMPS data, ignoring comment/header lines
    data = np.loadtxt(filename, comments="#")

    if data.ndim == 1:
        data = data.reshape(1, -1)

    if data.shape[1] < 2:
        raise ValueError(f"Expected timestep and Rg2 columns in {filename}")

    timestep = data[:, 0]
    rg2 = data[:, 1]

    # Use the last 50% of recorded data
    start = len(rg2) // 2
    rg2_equilibrium = rg2[start:]

    # Calculate average Rg2 and Rg
    avg_rg2 = np.mean(rg2_equilibrium)
    rg = np.sqrt(avg_rg2)

    # Frame-wise Rg statistics
    rg_frames = np.sqrt(rg2_equilibrium)

    std_rg2 = np.std(rg2_equilibrium, ddof=1)
    std_rg = np.std(rg_frames, ddof=1)

    results.append({
        "N": N,
        "Average_Rg2": avg_rg2,
        "Std_Rg2": std_rg2,
        "Rg": rg,
        "Std_Rg": std_rg
    })

# Create results table
df = pd.DataFrame(results)

print("\nPOLYMER ANALYSIS RESULTS")
print(df.to_string(index=False))

# Save numerical results
df.to_csv("polymer_results.csv", index=False)

N = df["N"].values
Rg = df["Rg"].values
Rg2 = df["Average_Rg2"].values

# Graph 1: Rg vs N
plt.figure()
plt.plot(N, Rg, 'o-', linewidth=2)
plt.xlabel("Number of beads (N)")
plt.ylabel("Radius of Gyration (Rg)")
plt.title("Radius of Gyration vs Polymer Size")
plt.grid(True)
plt.savefig("Rg_vs_N.png", dpi=300)
plt.show()

# Graph 2: Rg2 vs N
plt.figure()
plt.plot(N, Rg2, 'o-', linewidth=2)
plt.xlabel("Number of beads (N)")
plt.ylabel("Mean Square Radius of Gyration (Rg²)")
plt.title("Rg² vs Polymer Size")
plt.grid(True)
plt.savefig("Rg2_vs_N.png", dpi=300)
plt.show()

# Graph 3: Log-log scaling plot
log_N = np.log(N)
log_Rg = np.log(Rg)

nu, intercept = np.polyfit(log_N, log_Rg, 1)

plt.figure()
plt.plot(log_N, log_Rg, 'o', label="Simulation data")
plt.plot(log_N, nu * log_N + intercept, '-', label=f"Fit: nu = {nu:.4f}")
plt.xlabel("ln(N)")
plt.ylabel("ln(Rg)")
plt.title("Log-Log Scaling of Ring Polymer")
plt.legend()
plt.grid(True)
plt.savefig("Scaling_exponent.png", dpi=300)
plt.show()

print("\nScaling exponent (nu) =", nu)
print("\nAll analysis completed successfully!")
