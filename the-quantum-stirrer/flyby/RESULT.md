# Can a moving vortex catch a passing oscillon?

Four of six initially separated flybys met the finite-time orbital capture criterion in the 128-unit periodic box. At incoming speeds 0.05 and 0.11, the oscillon circled the original moving vortex on both sides of approach and stayed close through T = 1,400. Both 0.20 launches passed through. The predicted outcomes and the scoring rules were sealed locally in `26e8d22a` before any flyby was evolved. [Original call](CALL.md) · [Watch the primary flyby](the-flyby.mp4) · [Compare the six approaches](six-flybys.png)

## The primary encounter

The clockwise scalar bar started 37.04 units from the near positive vortex, moving upward on its right at speed 0.11. Its center entered a 10-unit radius at T = 246, passed within 3.25 units at T = 300, swung out again, and circled the moving core for 2.28 net counterclockwise turns through T = 1,400. Their greatest separation after entry was 13.51. They were 7.89 units apart at the end. The other vortex stayed at least 37.4 units from the bar even when distances were measured to its nearest periodic image. [Primary trajectory](tracks/v11-right-on.csv)

In the matched release with the interaction switched off, the bar moved upward at 0.1097 and the vortex downward at 0.0235 over the first 50 time units. The off run skimmed within 8.73 and was already 20 units away on its outgoing passage by T = 388. Erasing only the initial fluid phase preserved both starting density holes and kept the interaction on. That release had zero detected signed cores throughout and the bar continued upward to y = 73.39. The coupled bar ended at y = −34.57. [Coupling switched off](tracks/v11-right-off.csv) · [Initial phase erased](tracks/v11-right-erased.csv)

| Bar speed | Side of approach | First entry | First exit above 15 | Time inside | Closest distance | Largest resolved net turn |
| ---: | --- | ---: | --- | ---: | ---: | ---: |
| 0.05 | Left | 390 | Still inside at 1,400 | 1,010 | 0.21 | −1.29 |
| 0.05 | Right | 370 | Still inside at 1,400 | 1,030 | 2.07 | +1.86 |
| 0.11 | Left | 280 | Still inside at 1,400 | 1,120 | 0.31 | −1.91 |
| 0.11 | Right | 246 | Still inside at 1,400 | 1,154 | 3.25 | +2.28 |
| 0.20 | Left | 198 | 340 | 140 | 2.62 | −0.61 |
| 0.20 | Right | 176 | 318 | 140 | 4.86 | +0.37 |

Each time is a measured sample. Dwell ends at the last confirmed sample inside the limit, two units before the first measured exit. A turn is the change in the direction from the moving core to the bar's energy center. The largest signed excursion on one continuously resolved stretch is reported, with counterclockwise positive. If the center enters one mesh spacing of the core, the angular count starts afresh on the far side. On the two left-side catches the full-lap evidence comes before a later close crossing. The 0.21 and 0.31 distances there are subcell estimates on a 0.5 mesh. Both fast bars eventually went more than 30 units from the original vortex. Neither reentered 10 during its unambiguous first passage. [All six scores and matched controls](six-scores.json)

## Preparation and measurements

All launches use the same age-80,000 rotating collision remnant, scalar potential, U = 0.05 and density coupling g = 0.05 as the seeded-tip experiment. To set a translational velocity in the oscillating real field, we reconstructed free scalar snapshots on both sides of the archived rest time and sampled the Lorentz-transformed field and simultaneous time derivative on the lab-time slice. The bar began at (±8, −36). The two seeded fluid zeros began at (0, 0.17) and (−48, 0.17). They subsequently moved freely.

The ratios of incoming y momentum to bare scalar energy were 0.04986, 0.10964 and 0.19913 on the primary mesh. In all six launches less than 0.000027% of the scalar energy lay within one healing length of the near core. The midpoint between centers had 97.28% to 99.63% of mean fluid density. The entire initial complex fluid field, including the pair imprint and original density depletion around the distant bar, was identical in each coupling-on/off comparison. [Launch audits](launches.json) · [Preparation and tracking code](flyby.py)

Each trajectory measures the energy centroid in a periodic moving disk of radius 28.8. A signed phase winding identifies the cell containing each core. Bilinear interpolation of both parts of the complex fluid gives a subcell position. A larger surrounding loop separately checks the winding. Each capture required 600 time units inside a radius of 15 after first entry, a resolved orbit, a departing control and survival of the localized bar. A relative coordinate reaching half a box side or a close encounter with the distant partner ends eligibility. During the primary capture at least 93.39% of the initial moving-aperture scalar energy remained in that disk. All six coupled runs retained exactly two raw cores. The largest relative total-energy error among them was 0.02491%, and the largest relative particle-number error was below 6.4 × 10⁻¹². [Scoring method](measure.py)

Additional position estimates follow the bright part of the bar in the saved primary film. The energy centroids above 25%, 45% and 65% of each frame's peak gave 2.282, 2.283 and 2.285 net turns respectively from T = 250 to 1,400. Selecting the brightest quarter of the sampled pixels by rank gave 2.279 turns. Thus the bright body itself makes the turns visible in the centroid trace. The repeated field run used for this film reproduced the primary measurement file byte for byte. [Independent center measurements](audit.json)

## Numerical checks

Halving the grid spacing to 0.25 and reducing the timestep from 0.05 to 0.0125 gave the same T = 246 first entry, a closest approach of 3.24, a maximum post-entry distance of 13.50, and 2.29 net turns by T = 1,400. The fine-grid bar finished 7.94 units from its vortex. Across all 701 samples the bar center differed from the original grid by at most 0.242 units and the core by at most 0.045. The fine run's peak relative energy error was 0.00130%. Every near-core winding was independently confirmed by the larger loop. Its uncoupled counterpart crossed the 20-unit departure line at T = 388. [Three orbits in the vortex frame](vortex-view.png) · [Fine-grid measurements](checks/fine-v11-right-on.csv) · [Fine-grid matched control](checks/fine-v11-right-off.csv)

Doubling the square from side 128 to 256 while holding the vortex starting coordinates fixed delayed first entry from T = 246 to 256. The bar stayed within 13.18 of that moving core for the remaining 1,144 units and made 2.27 net turns. Its matched control departed past 20 at T = 404. The vortex ended on a different track in the larger fluid, so the agreement concerns capture and orbital motion, with measurable differences in the path across the box. [Wider-box coupled run](checks/wide-v11-right-on.csv) · [Wider-box matched control](checks/wide-v11-right-off.csv)

Halving the primary timestep through T = 400 shifted the measured bar center at most 0.0077 units and the core at most 0.0012. An independently implemented SciPy evolution from the same launch through T = 20 agreed to within 1.5 × 10⁻¹⁴ on bar position, 4.7 × 10⁻¹³ on core position, and 3.7 × 10⁻¹² on total energy. Both solvers were run here and use the same measurement code.

These measurements establish orbital capture of the bar's center for a finite observation time from a specified separated launch. The model contains a neutral vortex pair in a periodic condensate. The companion and the box influence the drift, and a diffuse bar interacts with the fluid before its center crosses the scoring radius. Indefinite binding, a sharp critical speed and the infinite-domain limit remain open.

## Replay

The self-contained archive includes the original three converted rest frames, the evolution and analysis code, the release record, every scored trajectory, and the 141 measured field frames in the film. Its manifest gives a SHA-256 hash for each member. Work in the extracted `stirrer/flyby` directory with NumPy, SciPy, Matplotlib and FFmpeg available.

```sh
python3 measure.py tracks --out replay-scores.json
python3 audit.py --out replay-audit.json
python3 visuals.py tracks --plot replay.png --orbits replay-orbits.png --film replay.mp4 --frames checks/film-frames.npz
python3 flyby.py prepare base 0.11 8 launch.npz
python3 flyby.py run launch.npz primary.csv on --reference --end 1400
```

On macOS the accelerated backend uses Apple's Accelerate framework. Compile it before running the six-case batch or omitting `--reference`. New runs write to a fresh destination.

```sh
mkdir -p ../runs
clang -O3 -fPIC -shared -framework Accelerate ../coupled.c -o ../runs/coupled.dylib
python3 batch.py fresh-tracks --jobs 5
python3 flyby.py prepare fine .11 8 fine-launch.npz
python3 flyby.py run fine-launch.npz fine-on.csv on --dt .0125
python3 flyby.py run fine-launch.npz fine-off.csv off --dt .0125 --end 510
python3 flyby.py prepare wide .11 8 wide-launch.npz
python3 flyby.py run wide-launch.npz wide-on.csv on
python3 flyby.py run wide-launch.npz wide-off.csv off --end 600
```
