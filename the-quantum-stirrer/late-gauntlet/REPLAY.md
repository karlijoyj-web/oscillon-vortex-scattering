# Repeat the late-time audit

All times, positions and spins use simulation units. The package includes the numerical traces, the two age-80,000 rest fields, the Gemini 4 Neon solver and prediction file, the independent GPT-6.2 Astra solver and the code that made the plots. The measurements live under `the-quantum-stirrer/late-gauntlet/`.

## Read the measured result

From the unpacked archive root, check the file hashes. NumPy, SciPy and Matplotlib suffice for reading the results and rendering the figures.

```sh
shasum -a 256 -c MANIFEST.sha256
cd the-quantum-stirrer/late-gauntlet
mkdir rebuilt
python3 score.py --out rebuilt/scores.json
python3 figure.py --out rebuilt
```

`scores.json` contains the lab coordinates, minimum-image distances, angular excursions, capture times and conservation checks. The radial rate in the snapshots is the change of separation over the preceding 50 time units. The speed is scalar momentum divided by localized scalar energy in the lab. The two measures answer different questions.

## Repeat a field evolution

The independent runner uses the independently implemented Lorentz boost, fixed-norm fluid relaxation, toroidal dipole imprint and bilinear winding-cell interpolation. It tracks the originally tagged target and its balancing partner separately. The launched reader always has native clockwise spin, speed 0.20 and center (−1.5, −84), except in the two explicit lane controls. The T3G writer starts at (14, −12) at speed 0.32. The T3E presence row uses the CCW writer at (12, −12). The `mid1` bar starts at (12, −60) at speed 0.28. Its signed target pairs have centers at (0, −24) and (−15, 26), with partners at (−128, −24) and (113, 26). The JSON beside each CSV records the actual release.

Build the native double steppers on macOS. Use a new output directory for each repetition. The boost cache is disposable and can be shared by repeated runs.

```sh
mkdir -p ../fast-spin-table/runs
clang -O3 -fPIC -shared -framework Accelerate ../fast-spin-table/rowfft.c -o ../fast-spin-table/runs/rowfft.dylib
clang -O3 -fPIC -shared -framework Accelerate parallel.c -o parallel.dylib
python3 campaign.py original off quiet-x quiet-xy quiet-bracket quiet-off lane --recorded --out rebuilt/runs --cache rebuilt/boosts
python3 campaign.py wide wide-off wide-native fixed-partner --recorded --out rebuilt/runs --cache rebuilt/boosts
python3 campaign.py fine fine-off fine-erased fine-mid1 dt-checks native-mid1 --recorded --out rebuilt/runs --cache rebuilt/boosts
```

The optional Metal step uses PyTorch MPS, compensated float32 state increments and host-side double measurements. A row's JSON identifies its backend. The `native-mid1` row uses native double precision from the initial rest-field preparation through T = 2,400. The `double-tail-mid1` row switches to native double at T = 1,400 from the fine Metal state. The CPU prefixes in `checks/` use the same releases with the all-double row transform. An independent unaccelerated NumPy/SciPy double evolution is available on other systems, for example `python3 trace.py mid1 rebuilt/portable.csv --portable --cache rebuilt/boosts --end 10`.

To run Neon's original double code on the fine launch from T = 0, the following command rebuilds the C executable, exports the packaged rest field in its binary format, runs the exact two dipoles and samples every ten time units. The code centers and pads the fine 128-unit rest field into the 256-unit simulation box.

```sh
python3 exact_mid1.py rebuilt/neon-fine.csv
```

## Sources and scoring

Files in `reference/` with `original` in their names are Neon's early traces. The coarse `long` file and the `quiet` reference rows come from Neon's later stress runs. The direct fine C rerun in this audit reproduced Neon's archived rows byte for byte through T = 450. That redundant run was stopped once the independent native evolution was underway. Its complete rows are in `native-mid1__direct-prefix.csv`. `neon-catalytic.c` is the original C source, SHA-256 `fde8ff5bc16861c4b4feb74b62536ec64ab84fe03dddd37e31cb596f15938a52`. The original sealed prediction file hashes to `fcbe87979af8b4b7d24d45ba8d8a44b94443083b22a32fd45ea4ed643e5ce5fd`. The public copy updates one model credit in the calibration note. Its predictions and thresholds are verbatim. This audit follows those results and the late cutoff requested by Karli J. Its parameter scans are exploratory.

The projections in the `late` section of the score decompose the measured increase in distance exactly, to roundoff. For each pair of adjacent relative position samples, take the dot product of each object's displacement with the sum of the two relative position vectors divided by the sum of their lengths. The scalar contribution and the negative of the vortex contribution add to the change of separation.

For the two-bar rows the local energy and centroid use Neon's radius 22. The single-bar double-flip row uses 28.8. Spin is `L20` about that centroid. An encounter begins inside 10 and ends outside 15. On the original unwrapped branch, a capture requires 600 consecutive time units on that visit, one resolved angular excursion of at least a turn, 75% localized energy and a departing matched coupling-off run. A half-box crossing of the bar relative to its target, a periodic partner approach inside 16, or a bar–bar approach inside 18 ends eligibility. Absolute cell-boundary crossing on its own is allowed. Distances involving images always use both periodic coordinates. Each endpoint of the x-only quiet pair has its own matched coupling-off control. The remaining quiet-position rows report re-entry and residence directly.
