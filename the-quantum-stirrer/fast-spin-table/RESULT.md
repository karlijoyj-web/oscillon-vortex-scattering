# The fast-bar spin truth table

On the first outward crossing of radius 15 in the 128-unit box, both incident spins came out counterclockwise around a +1 vortex and clockwise around a −1 vortex. All four signs survived halving the grid spacing and measuring the bar through three different apertures. Ten units farther out, that table had already changed. Both −1 runs were now counterclockwise. One of the +1 bars turned back before reaching the detector and was captured on its second visit. The box size also changed which incident spin came back. [Four-panel film](truth-table.mp4) · [Trajectories and outgoing spin](box-check.png)

## Four launches from the right

The real-scalar bar starts at (8, −36), moving up at 0.20. The Gross–Pitaevskii fluid contains a signed vortex near (0, 0.17) and an opposite partner 48 units away. All four near cores initially drift down. Positive intrinsic angular momentum means CCW. In the tables, spin means the actual scalar momentum about the energy centroid inside a radius-28.8 moving disk. Deflection is the signed turn of the scalar center's lab-frame velocity relative to its incoming direction. Times, lengths and angular momenta use simulation units. These are measurements of the model.

| Incoming spin × near winding | Spin at 15 | Spin at 25 | Spin at 30 | Lab deflection at 25 | Original-box outcome at spacing 0.5 |
| --- | ---: | ---: | ---: | ---: | --- |
| CW × +1 | +18.77 | +17.32 | +13.33 | +131.57° | Flipped once at T = 220.61 and crossed 30 at 800.81 |
| CCW × +1 | +14.60 | Unreached | Unreached | +73.12° at **15** | First outward excursion peaked at 19.17. Returned and qualified for capture at 1,830 |
| CW × −1 | −0.34 | +0.180 | +0.902 | +131.80° | Escaped with weak CCW spin after several transient reversals |
| CCW × −1 | −0.45 | +5.17 | +4.26 | +166.57° | Temporarily CW at 15. Escaped CCW |

The four incident spin magnitudes were 17.73. At radius 25 the first row retained nearly its entire initial magnitude with the sign reversed. In the third row the outgoing spin was only about 1% of the incident magnitude. A binary label hides the difference. All three escaping rows kept their measured output sign from 25 to 30.

| Incoming spin × near winding | Fine 128 spin at 15 | Fine 128 spin at 25 | Fine 128 spin at 30 | Fine 128 lab turn at 25 | 256 spin at 25, original grid | 256 spin at 25, fine grid |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CW × +1 | +19.00 | +18.18 | +13.77 | +131.55° | Unreached before capture | Unreached before capture |
| CCW × +1 | +14.59 | Unreached | Unreached | +73.55° at **15** | +10.15 | +10.05 |
| CW × −1 | −0.65 | +0.079 | +0.774 | +130.70° | −1.55 | −1.65 |
| CCW × −1 | −0.26 | +5.19 | +4.20 | +165.48° | +0.59 | +0.30 |

The finer 128-unit calculation uses spacing 0.25 and timestep 0.0125, against 0.5 and 0.05 on the original. Extending the original archived finer baseline past T = 850 resolved its 30-unit crossing at 874.85. At radius 25, the weak CW/−1 signal was positive in the 16-, 28.8- and 36-unit apertures on both 128-unit meshes. The wider 256-unit box gave a clockwise output for that row. For wide CCW/−1 even the sign at 15 became positive. A universal NOT operation fails at fixed winding. The local polarizing and spin-selective capture patterns depend on where, when and in which periodic domain the bar is read. [All radii, three apertures and three heading measures](readouts.csv)

## The return that changed the capture call

I scored escape on the original unwrapped encounter with the signed near core. For each visit the pair had to enter 10, remain inside 15 for 600 units, make at least one resolved net lap and preserve at least 75% of the bar's initial localized energy. Its matched uncoupled control had to depart past 20. Each later entry after an exit starts a fresh visit. A wrapped relative coordinate, loss of the tagged pair or approach within 16 of the distant partner ends the clean branch.

In the 128 box the CCW/+1 bar reached 19.17 after its first close approach. On its second visit it came within 10 at T = 1,230 and met the capture rule at 1,830. Through 3,200 it had made a resolved excursion of 4.08 laps. On the fine mesh the first outward leg reached 20.49. Re-entry came at 1,420, qualification at 2,020, and the subsequent orbit reached 3.64 laps through 3,200. Recording only its first exit through 15 would have missed both captures.

In the 256 box at original spacing, **CCW/+1** crossed 25 at T = 749.90 carrying +10.15 and bent +153.57°. Its clean branch ended after T = 819 when the distant partner approached. The farthest clean separation was 28.43. **CW/+1** turned back from 22.34, re-entered at 1,567 and qualified at 2,167. Its second visit reached 3.38 resolved laps through 3,200. The different periodic preparations have slightly different long-range flows even at release. The near core's initial downward speed was 0.02860 in the original box and 0.02937 in the doubled box at the same spacing. This comparison leaves the cause of the domain sensitivity open. [Per-visit times and orbital excursions](scores.json)

The 1,024-square fine grid in the 256 box confirmed **which input came back**. CW/+1 turned back from 19.92, re-entered at 1,324, qualified at **1,924** and stayed inside 15 through the deliberately shorter endpoint of 1,944. The matched uncoupled control had already departed past 20. CCW/+1 crossed 25 with +10.05 spin and a +151.77° lab deflection. Its clean track ended at T = 811 at a separation of 28.39. Both negative-winding rows crossed 30. CW/−1 carried −1.652 at 25 and −0.857 at 30, and CCW/−1 carried +0.302 at 25 and +1.167 at 30. The identity of the returning bar survived refinement in each box. Its capture time changed by about 200 units within each box.

This additional fine, wide calculation used compensated single-precision evolution on the GPU with double-precision diagnostics. Against the double solver on the fine 128 mesh, the weak row's 25-unit spin differed by 0.0000012. The 256-box coarse-grid GPU validation reproduced the double-solver capture time within one unit (2,166 versus 2,167). A separate 1,024-square double integration checked the launch through T = 5. The largest relative energy and fluid-norm drifts on the fine doubled-box table were 0.000051 and 0.000000043. The first 128-box table, both long T = 3,200 return trajectories at original spacing, and the discrete angular ledgers used double precision. [Precision checks](audit.json)

## The angular impulse ledger

Each row below ends on the first integer sample at or after the stated outward crossing. D is the actual change of angular momentum stored in the moving disk. I is the angular impulse exerted by the other field during the interaction part of every split-step kick. The two fields are measured independently with the same lever arm. The fluid columns below use reversed signs to allow direct comparison.

| Run and event | Integer T | D bar | −D fluid | I bar | −I fluid |
| --- | ---: | ---: | ---: | ---: | ---: |
| CW × +1, outward 25 | 629 | +35.0236 | −536.1353 | +37.0994 | +37.4397 |
| CCW × +1, outward 15 | 326 | −3.1772 | −1795.1893 | −3.4336 | −3.4363 |
| CW × −1, outward 25 | 433 | +18.0092 | +605.2639 | +19.2629 | +19.3996 |
| CCW × −1, outward 25 | 498 | −12.4794 | +575.7666 | −10.9260 | −10.8747 |
| CCW × +1, second-visit capture | 1,830 | −15.0819 | −2190.8997 | −12.6508 | −12.5709 |
| CW × +1, doubled-box second-visit capture | 2,167 | +29.1984 | −2231.8305 | +34.7093 | +34.8936 |

For the four first-pass events, the independently measured impulses agree in magnitude to within 0.91%. The moving disk also picks up fluid that crosses its boundary and changes its lever arm as the bar moves. At the base CCW/+1 capture, the moving aperture alone contributed +2571.08 to the stored fluid angular momentum. Each field's measured change closes against its interaction, self, free-drift and moving-aperture terms. A separate full-cell ledger about the fixed lab origin includes orbital motion and transport across the periodic coordinate cut. For example, in the baseline at T = 629 the fixed-cell coupling impulses on scalar and fluid were −31.9220 and +31.3002. The greatest absolute closure residual across the primary and refinement ledgers was below 0.00000005. [Full-precision event ledger](angular-ledger.csv) · [Discrete accounting and frame definitions](REPLAY.md)

## The untwisted twins and the true mirror

For each incident spin and partner placement, I erased the entire phase of its own wound initial field. The density at **both** holes agreed pointwise to floating-point accuracy, and zero windings were found throughout every clean control. I measured their outward passage from the initial near-hole site. The extra coupling-off releases keep the phase and set the interaction strength to zero.

| Incoming spin and distant-hole side | Untwisted spin at 25 | Untwisted spin at 30 | Lab turn at 25 | Finer-grid untwisted spin at 25 |
| --- | ---: | ---: | ---: | ---: |
| CW, west | −0.275 | −0.479 | −0.43° | −0.276 |
| CCW, west | +0.250 | +0.523 | −5.87° | +0.285 |
| CW, east | −1.517 | −1.515 | +4.62° | −1.509 |
| CCW, east | +0.355 | +0.713 | +3.16° | +0.361 |

All four retained the incident spin sign at 25 and 30 on both grids. The west-partner controls briefly crossed zero away from those outputs. The uncoupled bars retained almost all of their original spin and bent less than 0.003° at 25. The coupled, phase-erased controls therefore also show how much the bar can slow while the circulation is zero.

Reversing the bar meant reflecting **both** scalar field and velocity about its starting line x = 8, preserving the boost. Reversing the circulation meant reflecting the phase and moving the distant partner from −48 to +48. Each dipole started with its near core at (0, 0.17) and drifted downward. The CCW/−1 row on the **right** is the spatial reflection of the archived CW/+1 **left** launch. A supplementary reflection of the *whole* baseline, including the impact parameter, gave spin −17.316 and a −131.57° bend at 25 on the left, exactly opposite the baseline to the quoted precision. The original launch reproduced the archived field and its overlapping measured scalar trajectory exactly. [Numerical comparisons and density checksums](audit.json)

## What I called before running it

I called the strong baseline, the genuine parity relation, the opposite-sign interaction impulses and the signs of the untwisted outputs. My bets that all four would escape and that CW/−1 would leave clockwise in the original box both failed. I then called that the narrow CCW/+1 return would leave before qualifying. It caught. After seeing the wide CW/+1 pair turn back short of 25, I called re-entry before 2,400. It came back at 1,567. These are finite-time results for one speed, impact parameter, coupling and neutral periodic vortex pair. All solvers and checks ran locally. [Initial sealed calls](CALL.md) · [Narrow return call](RETURN.md) · [Wide return call](WIDE_RETURN.md)
