# Can the vortex give a standing bar spin?

The two numerical predictions by Claude Opus 5.5 both passed. In the 128-unit box, a bar launched with zero intrinsic angular momentum crossed outward through radius 15 carrying **+16.80** at the +1 vortex and **−1.11** at the −1 vortex. The finer grid gave **+16.91** and **−0.81**. Positive angular momentum is counterclockwise. [Figure](standing-spin.png) · [Sealed ranges](../../neon-pinwheel-check/CALL.md) · [Preparation and scoring fixed before the run](CALL.md)

## The three incoming spins at the same detector

All three bars travel up the right side at nominal speed 0.20. Each cell gives the bar's angular momentum about its own energy centroid at the first outward 15-unit separation after the two centers came within 10. The two entries in each cell are for grid spacings 0.5 and 0.25, respectively. The earlier spinning rows come from the fast-bar table. Their incident spin magnitudes were 17.73 and 17.89 on these grids.

| Incident bar | +1 vortex | −1 vortex |
| --- | ---: | ---: |
| Clockwise | +18.77 / +19.00 | −0.34 / −0.65 |
| **Standing** | **+16.80 / +16.91** | **−1.11 / −0.81** |
| Counterclockwise | +14.60 / +14.59 | −0.45 / −0.26 |
| Predicted range for the standing bar | +12 to +21 | −2 to +2 |

Both calls also passed when measured through radii 16 and 36 about the bar, on both grids. The ordinary measurement aperture is 28.8. The positive-winding encounter gives all three initial states a large CCW spin at this location. The negative-winding encounter leaves all three close to zero. The incoming direction, side and vortex current are linked by this geometry.

## What the bar did between readings

At the −1 vortex the standing bar reached **−10.04** at T = 199, while its center was still 9.50 units from the core. On the fine grid it reached **−10.05 at the same T**. It unwound to −1.11 at radius 15, then crossed 25 carrying **+2.85** and 30 carrying **+2.42** on the original grid. The finer values at 25 and 30 were +2.79 and +2.35. A small output at one radius leaves plenty of room for turning in the encounter.

At +1 the bar reached **+25.79** at T = 367 on the original grid (+25.65 on the fine grid), then passed 25 carrying +13.73 (+13.71 fine). On both meshes the distant partner approached the bar within 16 before a clean 30-unit reading. The branch was still measurable at separations of 29.40 and 29.49 at its respective last samples. [All crossing times, apertures and deflections](readouts.csv) · [Tracks and cross-checks](scores.json)

## Controls, preparation and angular impulses

The standing mixture was made from the archived age-80,000 rest seed. I averaged the real scalar field and its conjugate momentum with their respective x reflections, then boosted and translated the mixture to (8, −36). It retained 97.14% of the original boosted scalar energy. Its upward momentum divided by energy was 0.19917 on the original mesh and 0.19979 on the finer one. Its initial intrinsic spin was below 10⁻¹² in every aperture. It still carried translational momentum and passed the core off-center. The fluid density was equilibrated with the mixture before imprinting the dipole. Its opposite partner was at −48 for the +1 near core and +48 for the −1 near core.

| Additional check at radius 15 | +1 preparation / west partner | −1 preparation / east partner |
| --- | ---: | ---: |
| Erase phase, preserve the two density holes, original grid | −0.439 | −0.538 |
| Same erasure, finer grid | −0.379 | −0.533 |
| Keep the vortices, switch off the coupling | Within 10⁻¹² of zero | Within 10⁻¹² of zero |
| Mix the already boosted field and momentum, original grid | +16.804 | −1.387 |
| Double the box to 256, original spacing | +16.844 | +1.018 |

Erased controls had the same starting density as their respective wound runs to floating-point precision. No phase defects developed on their clean tracks, so their distances refer to the original near-hole site. The coupling-off controls used the actual tracked cores. Making the mirror mixture after the boost retained 96.92% of the original energy. In the wider box the weak output changed sign while its magnitude remained inside the predicted interval. The sealed prediction concerned the 128-unit box.

As a follow-up, I independently accumulated the interaction angular impulses in the moving disk from the actual split-step kicks. By T = 317 in the +1 run, the interaction had delivered **+16.9091** to the bar and **−16.9880** to the fluid. At T = 333 in the −1 run its cumulative contributions were **−0.0648** and **−0.0025**. At that sample the bar's total stored change was −1.5030, including −1.0740 from the scalar self kick, +0.0127 from free drift and −0.3769 from the moving aperture. Both full per-field ledgers closed within 3.0 × 10⁻⁹. These are end-of-step measurements. The sealed spin values are interpolated at the distance crossings. [Positive-vortex ledger](checks/plus-ledger.csv) · [Negative-vortex ledger](checks/minus-ledger.csv)

The portable NumPy/SciPy integrator reproduced both original-grid spin trajectories through their first exits, with maximum absolute spin disagreement below 1.2 × 10⁻¹⁰. Passing the unmodified rotating baseline through the new driver reproduced its archived trajectory and spin exactly through T = 329. All checks ran on the same machine.

## Replay

The archive includes the native source, prepared rest fields, archived boosted baselines, both sealed calls, raw time series, scores and plot. Verify the manifest in the extraction root and run these commands under `the-quantum-stirrer/zero-spin-flyby/`. The score and figure need Python, NumPy, SciPy and Matplotlib. New output names keep the archived evidence available.

```sh
python3 score_standing.py --out rebuilt
python3 figure.py --scores rebuilt/scores.json --output rebuilt/standing-spin.png
python3 standing.py prepare base before launches/base-before.npz
python3 standing.py run launches/base-before.npz plus rebuilt/plus.csv --backend portable --first-exit
python3 standing.py run launches/base-before.npz minus rebuilt/minus.csv --backend portable --first-exit
```

For a fine run, prepare `fine before` and use its resulting launch. The alternative mixture uses `base after`, and the finite-domain comparison uses `wide before`. Remove `--first-exit` to follow the bar to 30, the distant-partner cutoff or T = 1,400. The primary simulations and ledgers used doubles. To rebuild the macOS accelerators and repeat the coupling-impulse measurement on the supplied primary tracks:

```sh
mkdir -p ../runs ../fast-spin-table/runs
clang -O3 -fPIC -shared -framework Accelerate ../coupled.c -o ../runs/coupled.dylib
clang -O3 -fPIC -shared -framework Accelerate ../fast-spin-table/rowfft.c -o ../fast-spin-table/runs/rowfft.dylib
clang -O3 -fPIC -shared -framework Accelerate ../fast-spin-table/ledger.c -o ../fast-spin-table/runs/ledger.dylib
python3 impulse.py plus rebuilt/plus-ledger.csv
python3 impulse.py minus rebuilt/minus-ledger.csv
```
