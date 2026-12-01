# Repeat the capture-fission check

The package contains both age-80,000 scalar checkpoints, the field solvers, the signed-vortex and scalar-island measurements, and energy frames from both fine-grid runs. Each row starts from its own initial fields. All times and distances use simulation units.

## Check the files and read the results

At the root of an extracted archive, verify the manifest. From the study directory the remaining commands rebuild the score, the comparison plate and the film in a fresh directory. Reading, scoring and plotting use Python, NumPy, SciPy and Matplotlib. Rendering the MP4 also uses FFmpeg with libx264.

```sh
shasum -a 256 -c MANIFEST.sha256
cd the-quantum-stirrer/capture-fission
mkdir rebuilt
python3 score.py --out rebuilt/scores.json
python3 render.py --out rebuilt
```

## Evolve the fields again

On macOS, build the original parallel CPU stepper with Accelerate. Set each transform library to a single thread inside the explicit row batches. A cache holds the Lorentz-transformed initial bar for reuse. Each output directory must be new.

```sh
clang -O3 -fPIC -shared -framework Accelerate ../late-gauntlet/parallel.c -o ../late-gauntlet/parallel.dylib
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for spin in cw ccw; do
  python3 run.py "$spin" --out "rebuilt/runs/base-$spin" --cache rebuilt/boosts --threads 2
  python3 run.py "$spin" --out "rebuilt/runs/fine-$spin" --cache rebuilt/boosts --dx .25 --end 1200 --threads 5 --frames
  python3 run.py "$spin" --out "rebuilt/runs/wide-$spin" --cache rebuilt/boosts --length 512 --threads 3
done
for mode in off erased; do
  python3 run.py cw --mode "$mode" --out "rebuilt/runs/$mode" --cache rebuilt/boosts --threads 1
done
python3 score.py --runs rebuilt/runs --out rebuilt/rerun-scores.json
python3 render.py --runs rebuilt/runs --out rebuilt/rerun-figures
```

On other platforms pass `--portable` to use the NumPy/SciPy double implementation of the same split step. A short launch can be checked with `python3 run.py cw --portable --end 10 --out rebuilt/portable --cache rebuilt/boosts`. File hashes for generated figures or video depend on renderer and encoder versions.

The originating C solver is also included unchanged. For its coarse-grid launch, export the same checkpoint in its native binary layout and give the solver the two vortex coordinates explicitly. Use +1 as the last bar parameter for the counterclockwise input.

```sh
python3 - <<'PY'
import struct
import numpy as np
with np.load("../inputs/wide.npz") as data, open("rebuilt/wide.bin", "xb") as out:
    out.write(struct.pack("=id", len(data["phi"]), float(data["L"])))
    for name in ("phi", "pi"):
        out.write(np.asarray(data[name], dtype="=f8").tobytes())
PY
clang -O3 -framework Accelerate reference/fission_2d.c -o rebuilt/originating-solver
rebuilt/originating-solver --bin rebuilt/wide.bin --out rebuilt/originating-cw.csv --n 512 --L 256 --dt .05 --end 1400 --sample 10 --bar 10,-36,.28,-1 --pair 1,0,0,-128,0
```

## Release

The real scalar bar begins at (10, −36), traveling in +y at 0.28. Its conjugate momentum and field come from the same evolved rest checkpoint. To reverse its spin, reflect both across the horizontal axis before sampling the boosted time slice. The two initial scalar profiles with opposite spin are mirror-related. The encounter takes place in the same lab orientation and at the same speed and impact parameter. The positive vortex starts at the origin and the balancing negative vortex starts half a box to its left.

The fluid starts with its density relaxed around the bar at fixed norm, followed by the neutral periodic phase imprint. In the coupling-off control this same preparation evolves with g = 0. The phase-erased control starts with the same density and evolves with coupling on. Grid spacings 0.5 and 0.25 use time steps 0.05 and 0.0125. Doubling the box preserves spacing 0.5 and moves the partner to the new antipode.

## Measurement

1. Measure bare scalar energy at every lattice site using the kinetic term, potential and the symmetric share of four gradient bonds. Smooth this map with a periodic square average of half-width 2.5. Four-neighbor connected components above 0.05 seed the islands. Components touching opposite edges are joined. Seed energy must exceed 2. Alternative counts at 0.03 and 0.08 retain this seed condition.
2. Assign each site within 24 of a candidate to its nearest candidate using periodic distances. Recenter once on the unsmoothed scalar energy and repeat the assignment. Keep final islands with energy at least 8. Columns d1 and d2 order them by energy at that sample. Their inner energy fraction uses radius 12. The independent implementation includes every energy contribution in the aperture, including the small terms below the originating solver's density floor.
3. Every ten time units, identify both signed phase windings on periodic grid cells and interpolate the two real components of the complex field to locate the moving vortex. The sign of a larger contour is a separate measurement. Distances to a daughter and between daughters use both periodic coordinates.
4. Apply the original split score to the full contiguous interval. Two islands must persist for 500 time units with separation above 25, energies at least 25 and 20, combined energy at least 65, and both inner fractions at least 0.85. A second label by itself does not earn a pass. The score reports the first sample with two islands and the later time at which all duration requirements have been met.
5. Between T = 960 and 1,000, sample the signed real field every 0.5 time units at each measured energy center. Between the ten-unit measurements its position is extrapolated with localized momentum divided by energy. Positive-going zero crossings give the local oscillation period. These samples are independent of the positive scalar-energy map.

The original solver, its checked prediction hash, twelve sweep traces and six detailed or verification traces are in `reference/`. Seven of the independent rows have directly matched originals. The fine CCW run completes the spin comparison at that resolution. The score also recomputes the order of the first two islands, the first crossing of 0.85, and the maximum whole-bar quadrupole in every one of the twelve original survey rows.
