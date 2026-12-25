# Ring Polymer Project: Parts 1–3

**Team 7 | Molecular Dynamics**

## Objective and method

This report compares the mean-square radius of gyration of linear and single-ring polymers with N = 54, 108, and 216 beads. It uses the existing LAMMPS runs. The revised numerical results below are the values supplied for this update; no simulation was changed or rerun.

## Part 1: linear-chain scaling

The revised fit of ln(<Rg²>) against ln(N) has slope 2ν = 1.201, giving ν = 0.601 ± 0.026. This is above the ideal-chain value 0.5 and close to the self-avoiding-chain value 0.588. With only three short chain lengths, this is a finite-size estimate.

![Linear-chain scaling fit](linear_scaling.svg)

## Part 2: graph theory for one ring

The coarse graph has one vertex and one self-loop. The self-loop contributes two edge ends, so d₁ = 2 and A = [2]. With D = [2], the normalized Laplacian is `L = I − D⁻¹ᐟ² A D⁻¹ᐟ² = [1] − [2]/2 = [0]`. Its only eigenvalue is zero, so L⁺ = [0] and Tr(L⁺) = 0. The loop count is E − V + 1 = 1 − 1 + 1 = 1. The theorem gives `g = 3/E² [Tr(L⁺) + Loops/3 − 1/6] = 3[0 + 1/3 − 1/6] = 0.5`.

Physically, an ideal ring has half the mean-square size of an ideal linear chain with the same number of beads. Closing the chain constrains its random walk and makes it more compact.

## Part 3: ring versus linear

| N | Linear <Rg²> ± SE | Ring <Rg²> ± SE | gMD ± SE | Theory g | Difference |
|---:|---:|---:|---:|---:|---:|
| 54 | 25.7011607 ± 0.1149327 | 14.1836597 ± 0.0133403 | 0.5518685 ± 0.0025219 | 0.5000 | 0.0518685 |
| 108 | 56.3357604 ± 1.8260336 | 33.7097776 ± 0.3695541 | 0.5983726 ± 0.0204746 | 0.5000 | 0.0983726 |
| 216 | 135.9272899 ± 9.9154075 | 77.9844339 ± 1.8011761 | 0.5737217 ± 0.0438986 | 0.5000 | 0.0737217 |

All three MD ratios exceed the ideal-chain prediction. Repulsive LJ interactions prevent bead overlap, while graph theory describes a phantom walk. Finite chain length and correlated sampling also affect the comparison. At N = 216, the difference is about 1.68 propagated standard errors. These data do not establish how g changes with N.

![Rg² time series for all six systems](rg2_time.svg)

## Checks and visualizations

The existing logs show temperature averages close to 1.0; saved bond lengths stay below the FENE limit of 1.5. The linear data have N−1 bonds and rings have N bonds. Figures below show XY projections of saved final configurations; the periodic images are unwrapped for drawing.

![Linear chain, N = 108](N108.svg)

![Ring polymer, N = 108](ring_N108.svg)

## Reference

Cantarella, J., Deguchi, T., Shonkwiler, C. and Uehara, E. “Radius of gyration, contraction factors, and subdivisions of topological polymers.” *Journal of Physics A: Mathematical and Theoretical* 55 (2022), 475202.
