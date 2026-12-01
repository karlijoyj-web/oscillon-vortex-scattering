# Replay the fast-bar spin table

The archive contains the measured runs, the rendering frames, both meshes’ actual scalar and complex-fluid releases, the wider release, the original solver source, and the sealed calls. The two-dimensional simulation is a real scalar field coupled to a Gross–Pitaevskii fluid. All coordinates and angular momenta use simulation units. Python needs NumPy, SciPy, Pillow and Matplotlib. The movie uses FFmpeg with libx264.

## Read the saved experiment

From the extracted archive root, verify the manifest. Then work under `the-quantum-stirrer/fast-spin-table/`. New output directories keep the archived records available for comparison.

```sh
shasum -a 256 -c MANIFEST.sha256
cd the-quantum-stirrer/fast-spin-table
mkdir rebuilt
python3 results.py --output rebuilt
python3 film.py --film rebuilt/truth-table.mp4 --poster rebuilt/truth-table.png
python3 box_figure.py --output rebuilt/box-check.png
```

The score reads the two field centers at every integer time step. The movie reads the actual scalar energy maps saved every five units, with a common brightness scale and the color of the simultaneous intrinsic spin. The pink diamond marks the bilinear zero of the original signed vortex. Each camera translates with the midpoint of that pair and keeps its lab axes. The other three panels hold their final measured frame after they reach 30. The CCW/+1 panel continues the verified identical original-grid recording through 3,200. The clock advances faster after 1,400. The square map covers 64 by 64 units. Field brightness and sign are separate quantities.

## Repeat a release

On macOS, compile the double-precision accelerators from the extracted source. The row transform performs the same separable Fourier multiplier with contiguous batches on both axes. Its direct-transform field and spin comparisons are recorded in `audit.json`. The main field simulation can also run with portable NumPy/SciPy using `--portable` in place of `--row-fft` and without compiling a library. The per-kick native observer uses Accelerate.

```sh
mkdir -p ../runs runs
clang -O3 -fPIC -shared -framework Accelerate ../coupled.c -o ../runs/coupled.dylib
clang -O3 -fPIC -shared -framework Accelerate rowfft.c -o runs/rowfft.dylib
clang -O3 -fPIC -shared -framework Accelerate ledger.c -o runs/ledger.dylib
clang -O3 -fPIC -shared -DFAST_ROWS -framework Accelerate ledger.c -o runs/ledger-rows.dylib
clang -O3 -fPIC -shared -DFAST_ROWS -DFULL_BOX -framework Accelerate ledger.c -o runs/ledger-box.dylib
python3 experiment.py base cw-plus ccw-plus cw-minus ccw-minus --out rerun --jobs 2
python3 experiment.py base cw-plus-zero ccw-plus-zero cw-minus-zero ccw-minus-zero mirror --out rerun --jobs 2
python3 experiment.py base cw-plus-off ccw-plus-off cw-minus-off ccw-minus-off --out rerun --jobs 2
python3 ledger.py base cw-plus ccw-plus cw-minus ccw-minus --root rerun --jobs 2
python3 lab_ledger.py --root rerun --jobs 2
python3 experiment.py fine cw-minus --out rerun --row-fft --jobs 1
python3 ledger.py fine cw-minus --root rerun --row-fft --jobs 1
```

The fine main rows use the same calls with `mesh=fine`, step 0.0125 and spacing 0.25. To repeat the long CCW/+1 return, give it its own output directory and `--limit 3200`. The ordinary box length is 128. The wide rows use `wide` at spacing 0.5 and step 0.05 with identical physical launch centers, speed and 48-unit dipole separation. The wide boost can be rebuilt with `python3 ../flyby/flyby.py prepare wide 0.20 8 NEW-FILE.npz` and compared to the supplied arrays. The archived coarse/complex release is used directly in the baseline. Phase erasure is pointwise, separately for each incident spin and dipole orientation.

## Angular measurements

At each sample the scalar energy defines a moving center in the inherited 28.8-unit disk. The intrinsic bar momentum density is `−π Dφ`; the fluid current is `Im(conj(ψ) Dψ)`. Both use the centered lattice derivative. Each angular momentum uses its cross product with the same lever about the scalar-energy centroid within that disk. The additional spin apertures have radii 16 and 36. Positions and deflection angles stay in the lab coordinates even when the camera follows the pair.

For a threshold readout, interpolate spin at the first outward distance crossing before a subsequent 10-unit re-entry. Measure lab deflection between the scalar-center chord from T=0 to 20 and the 20-unit chord centered on the crossing. Positive angles turn counterclockwise. `readouts.csv` also gives the core-relative chord angle and an independent scalar-momentum heading. A missing threshold has empty spin and angle fields. A remote phase-erased density hole has no winding to follow, so the zero controls use distance from the initial near-hole site. An unresolved late chord remains empty.

## Exact discrete ledger

The event spin is interpolated. The impulse ledger ends on the first whole sample at or beyond the event, named `integer_t`. During each one-unit output interval the disk and lever are held at their measured start values. Every actual Strang potential kick and free drift contributes before the aperture is moved. Within each real-scalar kick, the obstacle supplies the exact increment from `δπ = −2 h g |ψ|² φ`. The bare scalar kick is evaluated separately. For the fluid, write the centered current as signed nearest-neighbor link currents. During a joint potential kick, a complex bond rotates through the total site-to-site phase difference. Its current increment equals the mean real part of that rotating bond times this phase difference. Multiply that same exact mean by the obstacle phase difference or the fluid self-potential difference to obtain their respective increments along the joint kick. The fluid impulse is measured from its own links.

The change during free drift is measured from the two actual field states. At the next sample the change in disk membership and lever is independently integrated against the final momentum densities. Thus `D = interaction + self + drift + aperture` for each field. The two interaction impulses can differ slightly in magnitude on a lattice. Their discrepancy is a measured quantity. No opposite-sign equality is imposed. The separate sampled spectral fluid torque is available in the raw tracks as `Tfluid_spec` for a comparison with the continuum obstacle gradient.

The full-cell ledger repeats the split-step accounting about the fixed lab origin with all cells included. Its scalar value includes orbital motion. A fixed rectangular periodic cell has a coordinate cut, and angular momentum can cross it. Free terms are retained explicitly. The full-cell and moving-disk answers therefore refer to different physical questions. The full-cell ledger is emitted by `lab_ledger.py`, which reads the original-grid tracks under the selected run directory. All saved full-precision readings are in `angular-ledger.csv` and the per-time CSVs.

The additional direct 512-grid recordings are in `crosschecks/`. They are marked prefixes with their actual endpoints. The separate portable run remeasures the weak CW/−1 output through the outer radius. All data and rendering were produced on the same machine.

## The fine doubled-box check

The additional 1,024 × 1,024 run uses the same spacing and time step as the fine 128-unit box. The compact rest fields in `../inputs/fine.npz` vanish outside radius 52. Center-pad those fields, recompute the relativistic boost in the 256-unit periodic cell, and prepare the larger-cell neutral fluid. `prepare_widefine.py` verifies the boosted fields against the smaller cell in the common region. It recreates the input from the supplied rest state. The decimal difference in the extreme tails includes the different periodic interpolation of the boost.

```sh
python3 prepare_widefine.py
python3 experiment.py widefine cw-plus ccw-plus --out rerun --metal --stop-after-catch --limit 3200 --jobs 1
python3 experiment.py widefine cw-minus ccw-minus --out rerun --metal --limit 1400 --jobs 1
python3 experiment.py widefine cw-plus-off ccw-plus-off --out rerun --metal --limit 350 --jobs 1
```

The optional Metal backend uses the installed PyTorch MPS FFT and a compensated float32 state update. It computes the small kinetic increment with the multiplier `expm1(−i k² dt / 2)`, and likewise evaluates the small complex potential increment before adding it. Diagnostic sums and positions still use double precision on the host. The double-precision solver and the independent portable implementation can evolve the fine doubled-box release with the same parameters. Select `--row-fft` or `--portable` for a double run. The moving fields in the movie, all original-box runs, the coarse doubled-box runs, and all kick-by-kick angular impulse ledgers come from double trajectories.

Three comparisons in `audit.json` measure the numerical precision of the additional backend. A 1,024-square double run checks the first five units, a fine 128-unit double run checks the weak spin from first exit through 30, and a 256-unit double run checks the second-visit capture through qualification on the coarser grid. The checksum archive contains both sets of measurements.

For the extended 128-unit CCW/+1 capture, `return-run/base/ledger/ccw-plus.csv` contains an independently accumulated discrete ledger through 3,200. The equivalent coarse doubled-box CW/+1 ledger is under `wide-return/wide/ledger/`. Outward-crossing rows and capture rows carry separate event labels in `angular-ledger.csv`.
