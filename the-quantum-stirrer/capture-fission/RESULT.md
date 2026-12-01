# A vortex splits a spinning oscillon and keeps one daughter

The clockwise bar split on the original grid, the finer grid and in the doubled periodic box. The counterclockwise bar on the same lane remained one localized island in each run. The starting point was (10, −36), the incoming speed was 0.28, and the target was a positive vortex initially at the origin. Every independent trajectory was evolved in native double precision from the initial fields. [Side-by-side film](one-vortex-two-spins.mp4) · [Four measured frames from each run](two-spins.png)

## One lane, two spins

| Periodic box | Spacing / time step | First two CW islands | First full fission score | CW daughter separation at T = 1,000 | CCW through endpoint |
|---|---|---:|---:|---:|---|
| 256 | 0.5 / 0.05 | 380 | 920 | 81.33 | One through 1,400 |
| 256 | 0.25 / 0.0125 | 380 | 920 | 81.62 | One through 1,200 |
| 512 | 0.5 / 0.05 | 390 | 930 | 73.31 | One through 1,400 |

The first two-energy-island column uses the originating study's threshold of 0.05 and a ten-unit sampling cadence. The full score requires 500 consecutive time units with both daughters well separated, energetic and compact. On the finer grid, raising the detection threshold to 0.08 advanced the first split label to 370. Lowering it to 0.03 moved the label to 390. All three thresholds gave a persistent split. The CCW runs and both original-grid CW controls (coupling off or initial phase erased) retained one island. [Fields and scoring methods](REPLAY.md)

## Where the energy went

At T = 1,000 the fine-grid daughters were 81.62 apart. Their distances from the moving positive core were 2.64 and 82.44. The nearer, lighter one held scalar energy 40.86 and the departing one 44.86. Each had more than 99.5% of its measured energy within radius 12, with dimensionless quadrupole amplitudes 0.080 and 0.019. Their intrinsic spins in the radius-24 apertures were +0.326 and +0.020. The signed scalar field at both centers repeatedly crossed zero during the late probe window. These observations identify two compact oscillating remnants over the measured time.

Together the two fine-grid apertures held 85.72 energy units. That is **98.25% of the scalar energy at T = 1,000** and **96.12% of the scalar energy at launch**. Bare scalar energy can change through coupling to the fluid. The remaining 1.75% of the contemporaneous scalar energy lies outside the two apertures. Interpreting it as the total energy radiated since launch would require a separate flux budget.

The lighter daughter remained nearest the positive vortex throughout the well-separated interval in all three CW runs. In the doubled box at T = 1,400 it lay 1.80 from the core, and the heavy daughter lay 112.44 away. The second, negative vortex remained in the periodic cell. The measurements establish continued residence at a moving core over these runs. The duration of binding beyond them and the detailed force that holds the daughter remain open.

## When the stretch crossed 0.85

The originating sweep reported a gap between the largest whole-bar stretch in intact and split runs. Its whole-bar meter continues to run after the island counter has found two objects. Reading the two measurements at the same times changes the interpretation.

| CW launch speed and offset | First two islands | First whole-bar stretch above 0.85 | Time of maximum stretch |
|---|---:|---:|---:|
| 0.28, +8 | 420 | 500 | 950 |
| 0.28, +10 | 380 | 410 | 660 |
| 0.28, +12 | 490 | 580 | 750 |
| 0.32, +10 | 360 | 420 | 490 |
| 0.32, +12 | 390 | 450 | 530 |

All five crossings followed the first two islands. On the +10 headline row the maximum measured pre-split L20 was +37.13, below the suggested +47 ceiling. The intact 0.32 CCW row reached +59.30. On the +12, 0.28 split row the largest pre-split stretch was about 0.823, overlapping the 0.824 reached by an intact bar at 0.24. The large late whole-bar quadrupole distinguishes these finished runs. It cannot establish a universal trigger for the neck breaking. Nor do small final daughter spins close the angular-momentum ledger for the fluid, coupling and outgoing waves. [Sweep and measured time ordering](scores.json)

## Cross-solver check

The independent code uses finite-difference scalar evolution, split-step spectral fluid evolution, independently implemented boost and preparation, periodic component labels, and bilinear tracking of signed vortex cells. Both implementations share the equations, numerical scheme, initial checkpoints and specified interventions. They use separately written field steppers and island diagnostics. The fine-grid CCW row adds coverage beyond the originating solver's archived comparisons. Every common ten-unit sample in the seven directly comparable runs gave the same island count. On the fine CW run the daughter centers agreed to 0.000071 units through the originating record's endpoint at T = 1,000.

The fine-grid Hamiltonian drift stayed below 1.18 × 10⁻⁵ and fluid-norm drift below 1.17 × 10⁻¹². Every phase-bearing run kept two opposite raw winding cells at every sample. In the fine CW run the nearer daughter stayed within 3.44 of the vortex from T = 420 through 1,200. Its late signed-field period was 6.53, compared with 6.44 for the departing daughter. At T = 1,200 the respective distances to the vortex were 2.79 and 101.96.

Whole-system Hamiltonian and fluid-norm checks, two winding counts, original time traces, per-sample comparisons, the exact qualifying intervals, and signed field probes are included. Different physical preparations, infinite-volume propagation and the broader high-speed scan lie outside this one-lane confirmation. The numerical predictions belong to the originating study. This independent check followed disclosure of its results. [Machine-readable values](scores.json) · [Replay](REPLAY.md)
