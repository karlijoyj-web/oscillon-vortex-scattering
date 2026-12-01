"""Score all eight launches and audit the order of events in the originating solver."""
import argparse
import json
from pathlib import Path

import numpy as np

from islands import wrap

HERE = Path(__file__).resolve().parent
REFERENCES = {
    "base-cw": "F_v28_b10_CW", "base-ccw": "F_v28_b10_CCW",
    "wide-cw": "box512_F_v28_b10_CW", "wide-ccw": "box512_F_v28_b10_CCW",
    "fine-cw": "fine_F_v28_b10_CW", "fine-ccw": None,
    "off": "F_v28_b10_off", "erased": "F_v28_b10_erased",
}


def read(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, delimiter=","))


def segments(t, mask):
    edges = np.diff(np.r_[False, mask, False].astype(int))
    return [(int(t[i]), int(t[j-1])) for i, j in zip(np.flatnonzero(edges == 1),
                                                      np.flatnonzero(edges == -1))]


def first(t, mask):
    return int(t[mask][0]) if np.any(mask) else None


def positions(a):
    return [a["d1_vortex"], a["d2_vortex"]]


def snapshot(r, initial):
    d1, d2 = positions(r)
    ids = (1, 2) if r["n"] == 2 else (1,)
    out = {}
    for i in ids:
        label = ("near" if i == (1 if d1 < d2 else 2) else "far") if len(ids) == 2 else "bar"
        out[label] = {name:float(r[f"d{i}_{name}"]) for name in ("E","tight","L","alpha","x","y")}
        d = r[f"d{i}_vortex"]
        out[label]["vortex_distance"] = float(d) if np.isfinite(d) else None
    localized = sum(p["E"] for p in out.values())
    return dict(lumps=out, scalar=float(r["E_scalar"]), localized=localized,
                fraction_of_scalar=float(localized / r["E_scalar"]),
                fraction_of_launch=float(localized / initial),
                separation=float(r["separation"]) if len(ids) == 2 else None)


def compare(a, reference, length):
    b = read(reference)
    first_time = max(a["t"][0], b["t"][0])
    last_time = min(a["t"][-1], b["t"][-1])
    times, ia, ib = np.intersect1d(a["t"], b["t"], return_indices=True)
    if len(times) < 2 or not np.array_equal(times, np.arange(first_time, last_time + 1, 10)):
        raise ValueError("The two solvers do not share the expected ten-unit samples")
    a, b = a[ia], b[ib]
    delta = {"through":int(times[-1]), "samples":len(times),
             "different_counts":int(sum(a["n"] != b["n_lumps"])),
             "scalar_energy":float(max(abs(a["E_scalar"] - b["E_tot"])))}
    for i in (1, 2):
        seen = (a["n"] >= i) & (b["n_lumps"] >= i)
        if seen.any():
            dx = wrap(a[f"d{i}_x"][seen] - b[f"l{i}_x"][seen], length)
            dy = wrap(a[f"d{i}_y"][seen] - b[f"l{i}_y"][seen], length)
            delta[f"d{i}_center"] = float(max(np.hypot(dx, dy)))
            delta[f"d{i}_energy"] = float(max(abs(a[f"d{i}_E"][seen] - b[f"l{i}_E"][seen])))
    if np.isfinite(a["vx"]).all():
        delta["target_center"] = float(max(np.hypot(wrap(a["vx"] - b["v0_x"], length),
                                                   wrap(a["vy"] - b["v0_y"], length))))
    return delta


def probe_scores(path):
    a = read(path)
    info = []
    for channel in ("phi1", "phi2"):
        y = a[channel]
        if not np.isfinite(y).all():
            continue
        t = a["t"]
        k = np.flatnonzero((y[:-1] <= 0) & (y[1:] > 0))
        crossings = t[k] - y[k] * (t[k+1] - t[k]) / (y[k+1] - y[k])
        info.append(dict(min=float(y.min()), max=float(y.max()),
                         rising_crossings=len(k), period=float(np.mean(np.diff(crossings)))
                         if len(k) > 1 else None))
    return info


def score_run(root, name):
    directory = root / name
    meta = json.loads((directory / "release.json").read_text())
    a = read(directory / "trace.csv")
    t = a["t"]
    if not np.array_equal(t, np.arange(0, meta["end"]+1, meta["sample"])):
        raise ValueError(f"Incomplete trajectory: {name}")
    if np.any(a["n"] < 1) or np.any(a["n"] > 2):
        raise ValueError(f"Lump count outside the two recorded slots in {name}")
    for i in (1, 2):
        if not np.isfinite(a[f"d{i}_E"][a["n"] >= i]).all():
            raise ValueError(f"Nonfinite measured energy: {name}")
    both = a["n"] == 2
    well = (both & (a["separation"] > 25) & (a["d1_E"] >= 25) & (a["d2_E"] >= 20)
            & (a["d1_E"] + a["d2_E"] >= 65) & (a["d1_tight"] >= .85) & (a["d2_tight"] >= .85))
    intervals = segments(t, well)
    intact = np.all(a["cores"] == (0 if name == "erased" else 2)) and np.all(a["net_charge"] == 0)
    H = a["H"][np.isfinite(a["H"])]
    N = a["N"][np.isfinite(a["N"])]
    dH = float(max(abs(H/H[0] - 1)))
    dN = float(max(abs(N/N[0] - 1)))
    score = dict(release=meta, cores_intact=bool(intact), max_relative_H=dH, max_relative_N=dN,
                 max_high_k=float(np.nanmax(a["high_k"])), two_islands=segments(t, both),
                 lower_threshold_two=segments(t, a["islands03"] == 2),
                 upper_threshold_two=segments(t, a["islands08"] == 2),
                 jointly_passing=intervals,
                 qualified_at=next((start+500 for start, end in intervals if end-start >= 500), None),
                 at_1000=snapshot(a[t==1000][0], a["E_scalar"][0]),
                 final=snapshot(a[-1], a["E_scalar"][0]), launch_scalar=float(a["E_scalar"][0]),
                 signed_probes=probe_scores(directory / "probes.csv"))
    if not intact or dN >= 1e-8 or dH >= (.0001 if meta["dx"] == .25 else .002):
        raise ValueError(f"Numerical criteria failed for {name}")
    if intervals:
        start, end = max(intervals, key=lambda interval: interval[1] - interval[0])
        sel = (t >= start) & (t <= end)
        d1, d2 = positions(a)
        score["resolved_daughters"] = dict(start=start, end=end,
                                          max_near_distance=float(np.minimum(d1[sel], d2[sel]).max()),
                                          min_far_distance=float(np.maximum(d1[sel], d2[sel]).min()),
                                          near_is_lighter_samples=int(np.sum(d2[sel] < d1[sel])),
                                          samples=int(np.count_nonzero(sel)))
    original = REFERENCES[name]
    if original:
        score["max_difference_from_neon"] = compare(a, HERE / "reference" / (original+".csv"), meta["length"])
    return score


def original_sweep():
    out = {}
    for path in sorted((HERE / "reference").glob("F_*.csv")):
        a = read(path)
        t = a["t"]
        split = first(t, a["n_lumps"] >= 2)
        pre = t < split if split is not None else np.ones(len(t), dtype=bool)
        pk = np.argmax(a["wb_a2"])
        out[path.stem] = dict(first_two=split, first_above_085=first(t, a["wb_a2"] > .85),
                              peak_alpha=float(a["wb_a2"][pk]), peak_alpha_at=int(t[pk]),
                              largest_pre_alpha=float(a["wb_a2"][pre].max()),
                              largest_pre_L20=float(a["wb_L20"][pre].max()))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=HERE / "runs")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    scores = {name:score_run(args.runs, name) for name in REFERENCES}
    with args.out.open("x") as stream:
        json.dump(dict(runs=scores, originating_sweep=original_sweep()), stream, indent=2, allow_nan=False)
        stream.write("\n")
