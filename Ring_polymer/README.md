# Linear and Ring Polymer Simulation (LAMMPS)

## Project overview

This project compares the structural behaviour of **linear polymer chains** and **cyclic (ring) polymers** for three chain sizes:

- \(N = 54\)
- \(N = 108\)
- \(N = 216\)

The simulations are performed using **LAMMPS** with bead-spring polymer interactions. The radius of gyration squared, \(R_g^2\), is recorded during the production run. The analysis compares the average \(R_g^2\) of linear and ring polymers and calculates the contraction factor

\[
g(N) = \frac{\langle R_g^2\rangle_{\mathrm{ring}}}
{\langle R_g^2\rangle_{\mathrm{linear}}}.
\]

The project also includes a theoretical calculation of the ring-to-linear contraction factor.

## Repository structure

```text
Ring_polymer/
│
├── N54/                         # Linear chain, N = 54
├── N108/                        # Linear chain, N = 108
├── N216/                        # Linear chain, N = 216
│
├── ring_N54/                    # Ring polymer, N = 54
├── ring_N108/                   # Ring polymer, N = 108
├── ring_N216/                   # Ring polymer, N = 216
│
├── generate_data.py             # Generate initial linear-chain data files
├── generate_ring.py             # Generate initial ring-polymer data files
├── analysis.py                  # Compare linear and ring simulation results
├── part2.py                     # Theoretical graph/Laplacian calculation
│
├── results.csv                  # Simulation comparison results
├── Rg2_time_series.png          # Time evolution of Rg²
├── gMD_vs_N.png                 # MD contraction factor versus N
│
└── output/
    ├── part2_theory_result.md   # Detailed theoretical calculation
    ├── result.csv               # Tabulated comparison results
    ├── results.csv              # Tabulated comparison results
    ├── report.pdf               # Project report
    └── ...                      # Additional plots and exported results
```

Each polymer simulation folder contains the following main files:

| File | Description |
|---|---|
| `data.lmp` | Initial bead positions and bond connectivity |
| `input.lmp` | LAMMPS input script |
| `log.lammps` | LAMMPS run log and thermodynamic output |
| `trajectory.lammpstrj` | Saved particle trajectory for visualization in OVITO |
| `rg2.dat` | Time series of radius of gyration squared |
| `final.data` | Final configuration written by LAMMPS |
| `*.png` | Polymer configuration/visualization images, where included |

## 1. Initial configuration generation

The initial configurations are generated using Python scripts.

### Linear polymer

`generate_data.py` generates linear chains for \(N = 54, 108, 216\). Consecutive beads are connected by bonds, giving \(N-1\) bonds for a chain containing \(N\) beads.

Run from the project root:

```bash
python generate_data.py
```

The script creates folders named `N54`, `N108`, and `N216`, each containing a `data.lmp` file.

### Ring polymer

`generate_ring.py` generates cyclic configurations for \(N = 54, 108, 216\). The beads are initially placed on a circle, and the last bead is connected to the first bead to close the ring. Each ring therefore has \(N\) bonds.

Run from the project root:

```bash
python generate_ring.py
```

**Folder-name note:** The current `generate_ring.py` script creates folders named `Ring_N54`, `Ring_N108`, and `Ring_N216` (capital `R`). The existing simulation folders and `analysis.py` use lowercase names: `ring_N54`, `ring_N108`, and `ring_N216`. For the analysis script to detect newly generated ring runs, use the lowercase folder names or change the generator's folder naming to `ring_N{N}`.

## 2. Molecular dynamics simulation

The molecular dynamics simulations are performed using LAMMPS. Each chain-size folder has its own `input.lmp` file and corresponding `data.lmp` configuration.

The input scripts use:

- **Units:** Lennard-Jones (`lj`)
- **Dimension:** 3D
- **Boundary conditions:** Periodic in all three directions
- **Atom style:** `bond`
- **Non-bonded interaction:** Shifted Lennard-Jones potential with cutoff \(2^{1/6}\sigma\)
- **Bond interaction:** FENE potential
- **Time step:** \(0.01\)
- **Thermostat/integration:** Langevin thermostat with NVE integration
- **Equilibration:** 2,000,000 steps
- **Production:** 20,000,000 steps

The scripts calculate the radius of gyration and save its square, \(R_g^2\), in `rg2.dat`. Particle coordinates are saved in `trajectory.lammpstrj` for visualization in OVITO.

### Run a simulation

Open a terminal in the required simulation directory and run:

```bash
lmp -in input.lmp
```

For example, to run the linear chain with \(N=54\):

```bash
cd N54
lmp -in input.lmp
```

For a ring polymer with \(N=54\):

```bash
cd ring_N54
lmp -in input.lmp
```

Repeat for all six folders. The executable may have a different name on your system (for example, `lmp_serial`); use the LAMMPS command available in your installation.

## 3. Visualization

The trajectory files can be opened in **OVITO** to inspect polymer configurations and their evolution.

- Linear-chain folders contain trajectories for open chains.
- Ring-polymer folders contain trajectories for closed chains.
- The image files in the respective folders show saved configuration/visualization snapshots.

To visualize a run, open its `trajectory.lammpstrj` file in OVITO.

## 4. Simulation analysis

`analysis.py` reads the `rg2.dat` files from matching linear and ring folders for each value of \(N\).

The script:

1. Reads the timestep and \(R_g^2\) data.
2. Divides each time series into five consecutive blocks.
3. Calculates the mean \(R_g^2\) and block-based standard error.
4. Calculates the molecular-dynamics contraction factor:
   \[
   g_{\mathrm{MD}}(N) =
   \frac{\langle R_g^2\rangle_{\mathrm{ring}}}
   {\langle R_g^2\rangle_{\mathrm{linear}}}.
   \]
5. Compares the MD value with the theoretical reference \(g = 0.5\).
6. Fits the linear-chain scaling relation:
   \[
   \langle R_g^2\rangle \propto N^{2\nu}.
   \]
7. Saves CSV tables and plots.

Install the Python dependencies if needed:

```bash
pip install numpy matplotlib
```

Run the analysis from the project root:

```bash
python analysis.py
```

The script writes the following files in the project root:

| Output | Description |
|---|---|
| `results.csv` | Mean \(R_g^2\), standard errors, MD contraction factor, theoretical value and difference |
| `Rg2_vs_N.png` | Linear and ring mean \(R_g^2\) versus chain size |
| `gMD_vs_N.png` | MD contraction factor versus chain size, with the theoretical reference |
| `Scaling_exponent.png` | Log-log fit for linear-chain \(R_g^2\) scaling |
| `Rg2_time_series.png` | \(R_g^2\) time series for the different chain sizes and topologies |

## 5. Theoretical calculation (Part 2)

`part2.py` performs the graph/Laplacian-based theoretical calculation included in this project. It writes the detailed derivation to:

```text
output/part2_theory_result.md
```

The output includes the graph representation, adjacency matrix, degree, normalized Laplacian, eigenvalues, pseudoinverse trace, independent-loop count and the calculated contraction factor. It also includes an ideal bead-graph Laplacian cross-check for \(N=54,108,216\).

Run:

```bash
python part2.py
```

The current implementation represents the ring topology in the main graph derivation as a **one-vertex graph with one self-loop**. The separate bead-by-bead cross-check constructs the \(N\)-vertex linear and ring graphs. Keep this distinction clear when describing the theoretical method in a report or presentation.

## 6. Current simulation results

The committed `output/results.csv` contains the following comparison:

| N | Linear mean \(R_g^2\) | Ring mean \(R_g^2\) | MD \(g\) | Theoretical \(g\) |
|---:|---:|---:|---:|---:|
| 54 | 25.7012 | 14.1837 | 0.5519 | 0.5000 |
| 108 | 56.3358 | 33.7098 | 0.5984 | 0.5000 |
| 216 | 135.9273 | 77.9844 | 0.5737 | 0.5000 |

These values are taken from the included results file. They show that the simulated ring polymers have a lower mean-square radius of gyration than the corresponding linear chains. The MD contraction factors are above the theoretical reference in these runs.

**Important:** Re-run `analysis.py` after changing or regenerating any `rg2.dat` file. The table above describes the results currently stored in the repository and may change after a new simulation or analysis.

## 7. Software requirements

- LAMMPS — molecular dynamics simulations
- Python 3
- NumPy — numerical calculations and eigenvalue analysis
- Matplotlib — plotting
- OVITO — trajectory visualization

## 8. Suggested workflow

1. Generate initial linear and ring configurations.
2. Check that each simulation folder contains `data.lmp` and `input.lmp`.
3. Run LAMMPS for all six systems: linear and ring polymers at \(N=54,108,216\).
4. Inspect the generated trajectories in OVITO.
5. Run `analysis.py` to compare \(R_g^2\), calculate \(g_{\mathrm{MD}}\), and generate plots.
6. Run `part2.py` to generate the theoretical calculation.
7. Use the CSV files, plots, theoretical derivation and report for the final analysis and presentation.

---

## Project summary

This project studies how polymer topology (linear versus ring) affects the radius of gyration for different chain sizes. Molecular dynamics simulations provide the structural data, while Python-based analysis compares the simulation results with the theoretical contraction-factor reference.
