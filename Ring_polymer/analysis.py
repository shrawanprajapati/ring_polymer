"""Analyze every matching linear and ring LAMMPS run in this project.

Expected folders are N<number>/rg2.dat and ring_N<number>/rg2.dat.
The script only reads simulation outputs and writes analysis CSV/plots.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
N_BLOCKS = 5
THEORY_G = 0.5


def read_rg2(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read timestep and Rg^2 columns, skipping LAMMPS comment lines."""
    data = np.loadtxt(path, comments="#", usecols=(0, 1), ndmin=2)
    if data.shape[0] == 0:
        raise ValueError(f"No Rg^2 observations found in {path}")
    if not np.all(np.isfinite(data)):
        raise ValueError(f"Non-finite timestep or Rg^2 value in {path}")
    if np.any(data[:, 1] < 0):
        raise ValueError(f"Negative Rg^2 value found in {path}")
    return data[:, 0], data[:, 1]


def mean_and_block_se(values: np.ndarray) -> tuple[float, float, np.ndarray]:
    """Return mean and standard error from five consecutive equal-size blocks."""
    if values.size < N_BLOCKS:
        raise ValueError(f"Need at least {N_BLOCKS} observations, got {values.size}")
    blocks = np.array_split(values, N_BLOCKS)
    block_means = np.asarray([block.mean() for block in blocks], dtype=float)
    mean = float(values.mean())
    se = float(block_means.std(ddof=1) / np.sqrt(N_BLOCKS))
    return mean, se, block_means


def find_runs(prefix: str, pattern: str) -> dict[int, Path]:
    runs: dict[int, Path] = {}
    for folder in ROOT.iterdir():
        match = re.fullmatch(pattern, folder.name)
        if folder.is_dir() and match:
            runs[int(match.group(1))] = folder / "rg2.dat"
    return runs


def main() -> None:
    linear = find_runs("linear", r"N(\d+)")
    rings = find_runs("ring", r"ring_N(\d+)")
    all_sizes = sorted(set(linear) | set(rings))
    if not all_sizes:
        raise FileNotFoundError(f"No N*/rg2.dat or ring_N*/rg2.dat folders found under {ROOT}")

    rows: list[dict[str, float | int]] = []
    series: dict[tuple[int, str], tuple[np.ndarray, np.ndarray]] = {}
    linear_for_fit: list[tuple[int, float]] = []

    for n in all_sizes:
        if n not in linear or n not in rings:
            missing = "linear" if n not in linear else "ring"
            print(f"Skipping N={n}: missing {missing} run")
            continue

        linear_steps, linear_values = read_rg2(linear[n])
        ring_steps, ring_values = read_rg2(rings[n])
        linear_mean, linear_se, linear_blocks = mean_and_block_se(linear_values)
        ring_mean, ring_se, ring_blocks = mean_and_block_se(ring_values)

        g_md = ring_mean / linear_mean
        g_se = g_md * np.sqrt((ring_se / ring_mean) ** 2 + (linear_se / linear_mean) ** 2)
        rows.append({
            "N": n,
            "linear_Rg2": linear_mean,
            "linear_SE": linear_se,
            "ring_Rg2": ring_mean,
            "ring_SE": ring_se,
            "g_MD": g_md,
            "g_SE": g_se,
            "g_theory": THEORY_G,
            "difference": g_md - THEORY_G,
        })
        series[(n, "Linear") ] = (linear_steps - linear_steps[0], linear_values)
        series[(n, "Ring") ] = (ring_steps - ring_steps[0], ring_values)
        linear_for_fit.append((n, linear_mean))
        print(
            f"N={n}: linear blocks={np.round(linear_blocks, 5)}, "
            f"ring blocks={np.round(ring_blocks, 5)}"
        )

    if not rows:
        raise ValueError("No N value has both a linear and a ring Rg^2 series")

    columns = ["N", "linear_Rg2", "linear_SE", "ring_Rg2", "ring_SE",
               "g_MD", "g_SE", "g_theory", "difference"]
    csv_path = ROOT / "results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    ns = np.asarray([row["N"] for row in rows], dtype=float)
    linear_means = np.asarray([row["linear_Rg2"] for row in rows], dtype=float)
    linear_errors = np.asarray([row["linear_SE"] for row in rows], dtype=float)
    ring_means = np.asarray([row["ring_Rg2"] for row in rows], dtype=float)
    ring_errors = np.asarray([row["ring_SE"] for row in rows], dtype=float)
    g_values = np.asarray([row["g_MD"] for row in rows], dtype=float)
    g_errors = np.asarray([row["g_SE"] for row in rows], dtype=float)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.errorbar(ns, linear_means, yerr=linear_errors, fmt="o-", capsize=4, label="Linear")
    ax.errorbar(ns, ring_means, yerr=ring_errors, fmt="s-", capsize=4, label="Ring")
    ax.set(xlabel="Number of beads (N)", ylabel="Mean-square radius of gyration, <Rg^2>",
           title="Rg^2 versus polymer size")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "Rg2_vs_N.png", dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.errorbar(ns, g_values, yerr=g_errors, fmt="o", capsize=4, label="MD")
    ax.axhline(THEORY_G, color="black", linestyle="--", label="Graph theory (g = 0.5)")
    ax.set(xlabel="Number of beads (N)", ylabel="Contraction factor, g",
           title="Ring-to-linear contraction factor")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "gMD_vs_N.png", dpi=300)
    plt.close(fig)

    fit_ns = np.asarray([item[0] for item in linear_for_fit], dtype=float)
    fit_rg2 = np.asarray([item[1] for item in linear_for_fit], dtype=float)
    if fit_ns.size >= 2:
        slope, intercept = np.polyfit(np.log(fit_ns), np.log(fit_rg2), 1)
        nu = slope / 2.0
        xfit = np.linspace(np.log(fit_ns.min()), np.log(fit_ns.max()), 100)
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.plot(np.log(fit_ns), np.log(fit_rg2), "o", label="Linear-chain data")
        ax.plot(xfit, slope * xfit + intercept, "-", label=f"Fit: 2nu={slope:.4f}, nu={nu:.4f}")
        ax.set(xlabel="ln(N)", ylabel="ln(<Rg^2>)", title="Linear-chain scaling")
        ax.grid(True, alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(ROOT / "Scaling_exponent.png", dpi=300)
        plt.close(fig)
        print(f"Linear scaling: 2nu={slope:.6f}, nu={nu:.6f}")

    fig, axes = plt.subplots(max(1, len(all_sizes)), 1, figsize=(9, 2.5 * max(1, len(all_sizes))), squeeze=False)
    for ax, n in zip(axes[:, 0], all_sizes):
        for topology, color in (("Linear", "tab:blue"), ("Ring", "tab:red")):
            if (n, topology) not in series:
                continue
            steps, values = series[(n, topology)]
            ax.plot(steps, values, color=color, linewidth=0.8, alpha=0.8, label=topology)
        ax.set_title(f"N={n}")
        ax.set_xlabel("Production step (relative)")
        ax.set_ylabel("Rg^2")
        ax.grid(True, alpha=0.25)
        ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "Rg2_time_series.png", dpi=200)
    plt.close(fig)

    print(f"\nResults for N={', '.join(str(n) for n in ns.astype(int))}")
    for row in rows:
        print(row)
    print(f"Saved {csv_path} and all analysis plots under {ROOT}")


if __name__ == "__main__":
    main()
