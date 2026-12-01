# Oscillon–vortex scattering

A moving vortex can capture a spinning oscillon, change its spin, or split it into two localized, oscillating daughters in this coupled wave model. For the split shown below the starting speed, lane and positive vortex are the same in both runs. Reversing the incoming spin changes the outcome. On the clockwise run the lighter daughter stays at the core while the heavier one leaves. On the counterclockwise run the bar stretches and recovers.

![Fine-grid scalar-energy fields for the clockwise and counterclockwise launches](the-quantum-stirrer/capture-fission/two-spins.png)

[Watch both fine-grid runs](the-quantum-stirrer/capture-fission/one-vortex-two-spins.mp4) · [Fission measurements](the-quantum-stirrer/capture-fission/RESULT.md) · [Reproduce the comparison](the-quantum-stirrer/capture-fission/REPLAY.md)

Vortices can already trap impurities in their cores. Here the incoming oscillon holds itself together before the encounter, and both daughters continue to oscillate after the split. [Prior work](#prior-work)

## Model

The real scalar field φ and the complex fluid field ψ evolve on a square periodic domain, in simulation units,

$$
\partial_t^2\phi = \nabla^2\phi-\phi+\phi^3-1.08\phi^5-2g|\psi|^2\phi,
\qquad
i\partial_t\psi = \left[-\tfrac12\nabla^2+u(|\psi|^2-1)+g\phi^2\right]\psi .
$$

The main coupled runs use u = g = 0.05 and unit mean fluid density. The coupling energy density is gφ²|ψ|². The scalar seed is an age-80,000 rotating remnant with a reproducible snapshot on each spatial mesh. A partner of opposite winding balances each encounter vortex in the periodic cell.

## Measurements

| Experiment | Result in the tested geometry |
|---|---|
| [Orbital capture from a flyby](the-quantum-stirrer/flyby/RESULT.md) | Four of six initially separated launches met the finite-time capture rule. The primary bar circled the moving core 2.28 times. |
| [Spin on a right-side passage](the-quantum-stirrer/fast-spin-table/RESULT.md) | Both incoming spins emerged counterclockwise at the first outward crossing of radius 15 around a positive vortex. The study includes separate measured angular impulses for each field. |
| [Standing-bar prediction](the-quantum-stirrer/zero-spin-flyby/RESULT.md) | A bar prepared with zero intrinsic spin emerged at +16.80 around the positive vortex and −1.11 around the negative vortex. The two prespecified intervals also held on a finer grid. |
| [Two successive changes of spin](the-quantum-stirrer/late-gauntlet/double-flip-late.png) | The bar went clockwise, counterclockwise, then clockwise on both grids. At T = 2,400 its distance from the second vortex was 80.50 on the coarse grid and 4.12 on the fine grid. |
| [A second bar reads the first encounter](the-quantum-stirrer/late-gauntlet/reader-scattering.png) | In the 256-unit box the first bar's spin determined whether the second returned and met the capture rule. In the 512-unit box both second bars left through T = 3,000. [Controls and trajectories](the-quantum-stirrer/late-gauntlet/RESULT.md) |
| [A vortex splits one bar and keeps one daughter](the-quantum-stirrer/capture-fission/RESULT.md) | At speed 0.28 and impact parameter +10, clockwise split and counterclockwise stayed whole. Independent field evolution reproduced the spin dependence on the original grid, a finer grid and a doubled periodic box. |

## Scope

These are finite-time numerical observations of a chosen density coupling. The box size changes some scattering outcomes. Independent implementations share the release, discrete equations and integration scheme. Refinement changes the initial sampled bar as well as the mesh. The split holds at the three tested resolutions and domain combinations on this lane. The fission measurements do not establish a universal stretch threshold, a complete spin-transfer budget, or indefinite binding.

In all five split runs in the original sweep, the stretch first exceeded 0.85 after two energy islands had already appeared. On the featured launch, two islands appeared at T = 380. The stretch crossed 0.85 at T = 410, when the measurement already included their separation. [Timing for all five launches](the-quantum-stirrer/capture-fission/RESULT.md#when-the-stretch-crossed-085)

The near-daughter distance measures continued residence at the core. Orbital capture of an intact bar uses a different, prespecified test including a resolved revolution. A local energy fraction uses the scalar energy at the stated time. The conserved energy also includes the fluid and the coupling.

## Prior work

**A second field held in a vortex core.** Packard and Sanders detected electrons trapped on quantized vortex lines in rotating helium in 1969. Williams and Packard photographed the lines in 1974. In two-component condensates, one state can fill the other's vortex core, and a bright soliton can sit in a vortex of the other component. Richaud and colleagues describe vortices with massive cores, and Edmonds, Eto and Nitta study impurities held in two-dimensional vortices. [Electron trapping (1969)](https://doi.org/10.1103/PhysRevLett.22.823) · [Photographs (1974)](https://doi.org/10.1103/PhysRevLett.33.280) · [Anderson et al. (2000)](https://doi.org/10.1103/PhysRevLett.85.2857) · [Law et al. (2010)](https://doi.org/10.1103/PhysRevLett.105.160405) and [erratum (2011)](https://doi.org/10.1103/PhysRevLett.106.199903) · [Richaud et al. (2020)](https://doi.org/10.1103/PhysRevA.101.013630) and [2021](https://doi.org/10.1103/PhysRevA.103.023311) · [Edmonds et al. (2021)](https://arxiv.org/abs/2010.14276)

**A self-bound field in a vortex.** Loginov found a stationary vortex–Q-ball pair in two space dimensions. The Q-ball occupies a second complex field with its own sextic potential. Its density can peak at the vortex centre. The two fields interact through a shared gauge field. Loginov and Gauzshtein also found excited states. For nonzero azimuthal number the Q-ball amplitude vanishes on the axis (Eq. 20d). These papers solve for stationary profiles and give a close precedent for the retained daughter's location. [Loginov (2018)](https://arxiv.org/abs/1901.00993) · [Loginov and Gauzshtein (2020)](https://link.springer.com/article/10.1140/epjc/s10052-020-08715-z)

**Capture of an impurity by a vortex.** Berloff and Roberts followed an impurity into a rectilinear vortex in a three-dimensional condensate. Pshenichnyuk and Berloff coupled a xenon atom's wave function to superfluid helium through a density interaction of the same form as $g\phi^2|\psi|^2$. Capture depended on binding energy and impact parameter. Kelvin waves carried energy away, while a model using the Bernoulli force alone produced only elastic scattering. In some scattering runs, a small part of the wave function stayed on the vortex as the rest left, which the authors interpreted as a probability of capturing the atom. Their xenon wave function has no self-binding interaction. In the present simulation each daughter is a localized concentration of scalar energy with a measured oscillation of its own. [Berloff and Roberts (2000)](https://doi.org/10.1103/PhysRevB.63.024510) · [Pshenichnyuk and Berloff (2016), pp. 5–6](https://arxiv.org/pdf/1608.04157) · [Signed-field probes](the-quantum-stirrer/capture-fission/REPLAY.md#measurement)

**The spinning bar.** The incoming bar is the remnant from the rotating-oscillon-pair study. That study compares it with the rotating multipole oscillons of Wang, Xie and Zhou in a single real scalar field. [Starting fields and comparison](https://github.com/karlijoyj-web/rotating-oscillon-pair) · [Wang, Xie and Zhou (2023)](https://doi.org/10.1103/PhysRevD.108.025006)

**One part kept, one thrown out.** Hills showed that when a binary star passes a massive black hole, one star can stay bound and the other can leave at high speed. The analogy here is the outcome. For shallow stellar encounters, coplanar binaries rotating with the orbit are particularly vulnerable. For an individual star, prograde spin can also aid tidal disruption. A self-gravitating soliton core in a host's tidal field can become a tidally locked ellipsoid before disruption. [Hills (1988)](https://www.nature.com/articles/331687a0) · [Brown et al. (2018)](https://arxiv.org/abs/1804.02911) · [Golightly et al. (2019)](https://arxiv.org/abs/1901.03717) · [Du et al. (2018)](https://doi.org/10.1103/PhysRevD.97.063507)

Here both bars sweep counterclockwise about the moving vortex on their first pass. The clockwise bar enters spinning against its path. In all three matched pairs its intrinsic angular momentum has turned positive by its closest sampled approach at T = 200. That first-pass distance is 6.05–6.25 for clockwise and 9.17–9.37 for counterclockwise. Before the clockwise split at T = 380–390, the clockwise peak intrinsic angular momentum is +34.6 to +38.1. Over the same intervals the intact counterclockwise bar peaks higher in each matched pair, at +36.9 to +41.7. The tracks show that the approach distance and the spin history both changed. Which decides the split remains open. [All six tracks, sampled every ten time units](the-quantum-stirrer/capture-fission/runs/)

**Angular momentum and fission in soliton encounters.** Rotating optical propeller solitons exchange angular momentum in collisions. A discrete vortex soliton and a fundamental soliton can exchange orbital angular momentum, and the vortex's charge can flip. Both examples use a single optical field. Collisions between Q-balls also show charge transfer and fission. [Pigier et al. (2001)](https://opg.optica.org/ol/abstract.cfm?uri=ol-26-20-1577) · [Gan et al. (2014)](https://doi.org/10.1103/PhysRevA.89.013844) · [Battye and Sutcliffe (2000)](https://arxiv.org/abs/hep-th/0003252)

**Oscillons from vortices.** Other studies start with a vortex and an antivortex and follow the oscillon produced when they annihilate. Su and colleagues also propose forming oscillons by colliding oppositely charged Josephson vortices in linearly coupled condensates. Here the oscillon and the vortex both exist before the flyby. [Gleiser and Thorarinson (2007)](https://doi.org/10.1103/PhysRevD.76.041701) · [Canillas Martínez et al. (2026)](https://doi.org/10.1103/y7dq-t9y5) · [Su et al. (2015)](https://doi.org/10.1103/PhysRevA.91.023631)

**Reach of the search.** The AI-assisted literature check (Claude Opus 5.5, 1 December 2026) searched the web and arXiv full text for “oscillon vortex”, “Q-ball vortex”, “soliton captured by vortex” and “bright soliton vortex scattering”. It found stationary vortex–Q-ball pairs and dynamical impurity capture. It found no report of a separated oscillon, Q-ball or breather scattering off a vortex in another field. In particular, it found no counterpart to a vortex changing the intrinsic spin of a passing oscillon or splitting it into two oscillating daughters and retaining one at its core.

## Reproduction and source records

Unpack the directory and run `shasum -a 256 -c MANIFEST.sha256` at its root. The individual studies include their own calls, field code, checkpoints, numerical traces and replay instructions. On compatible systems the double solver can also be run through NumPy and SciPy. Original study archive hashes are recorded in `SOURCE-ARCHIVES.sha256`. The earlier flyby source directory is normalized to the shared `the-quantum-stirrer` path. The standing-bar prediction is represented by its two numerical lines and the full record's hash.
