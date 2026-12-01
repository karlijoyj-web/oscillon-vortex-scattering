"""Measure finite-time passages, signed angular excursions and moving-core separation."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "flyby"))
from measure import longest_turn


def data(path):
    a = np.genfromtxt(path, delimiter=",", names=True)
    if len(a) < 2 or a["t"][0] != 0 or np.any(np.diff(a["t"]) != a["t"][1]):
        raise ValueError(f"Broken time axis: {path}")
    return a


def pos(a, key):
    return a[key + "_x"] + 1j * a[key + "_y"]


def image(z, length):
    return ((z.real + length/2) % length - length/2
            + 1j * ((z.imag + length/2) % length - length/2))


def coord(z):
    return [float(z.real), float(z.imag)]


def middle(a):
    core = "c2" if "c2_x" in a.dtype.names else "c0"
    bar = "b1" if "b1_x" in a.dtype.names else "b0"
    return bar, core


def visits(a, meta, stop, bar, core, off_at):
    t = a["t"][:stop]
    z = (pos(a, bar) - pos(a, core))[:stop]
    r = abs(z)
    initial_energy = a[bar + "_E"][0]
    e = a[bar + "_E"][:stop] / initial_energy
    resolved = ((r > meta["dx"]) & (a[core + "_ok"][:stop] == 1)
                & (a["cores"][:stop] == len(meta["cores"])))
    results = []
    start = 0
    while start < len(t):
        indices = np.flatnonzero(r[start:] <= 10)
        if not len(indices):
            break
        lo = start + indices[0]
        exits = np.flatnonzero(r[lo:] > 15)
        hi = lo + exits[0] if len(exits) else len(t)
        sel = slice(lo, hi)
        turns = longest_turn(t[sel], z[sel], resolved[sel])[0]
        first_qualified = None
        for j in range(lo + int(np.ceil(600 / t[1])), hi):
            if off_at is None or t[j] < off_at or e[:j+1].min() < .75:
                continue
            obs = slice(lo, j+1)
            if abs(longest_turn(t[obs], z[obs], resolved[obs])[0]) >= 1:
                first_qualified = int(t[j])
                break
        results.append(dict(enter=int(t[lo]), exit=int(t[hi]) if hi < len(t) else None,
                            until=int(t[hi-1]), dwell=int(t[hi-1] - t[lo]),
                            turns=float(turns), min_energy_fraction=float(e[sel].min()),
                            qualifies=first_qualified))
        start = hi
    return results


def control_depart(path):
    a = data(path)
    b, c = middle(a)
    d = abs(pos(a, b) - pos(a, c))
    passing = np.flatnonzero(d <= 10)
    if not len(passing):
        return None
    j = passing[0]
    outward = np.flatnonzero(d[j:] >= 20)
    return int(a["t"][j + outward[0]]) if len(outward) else None


def score(path, family):
    a = data(path)
    meta = json.loads(path.with_suffix(".json").read_text())
    t, length = a["t"], meta["length"]
    if t[-1] != meta["end"]:
        raise ValueError(f"Incomplete trace: {path}")
    b, c = middle(a)
    core = pos(a, c)
    record = dict(end=int(t[-1]), engine=meta["engine"], length=length, dx=meta["dx"],
                  dt=meta["dt"], Hmax=float(np.nanmax(abs(a["H"]/a["H"][0]-1))),
                  Nmax=float(np.nanmax(abs(a["N"]/a["N"][0]-1))),
                  high_k=float(np.nanmax(a["high_k"])), cores_min=int(min(a["cores"])),
                  cores_max=int(max(a["cores"])), charge_max=int(max(abs(a["net_charge"]))))
    if path.stem == "bare":
        record["target"] = {str(int(tt)): coord(core[i]) for i,tt in enumerate(t) if tt % 100 == 0}
        return record
    bar = pos(a, b)
    partner = pos(a, "c" + str(int(c[1:])+1))
    rel = bar - core
    d = abs(image(rel, length))
    dp = abs(image(bar - partner, length))
    stop_mask = (abs(rel.real) >= length/2) | (abs(rel.imag) >= length/2) | (dp < 16)
    reader_writer = None
    if b == "b1":
        reader_writer = abs(image(bar - pos(a, "b0"), length))
        stop_mask |= reader_writer < 18
        record.update(min_bars=float(min(reader_writer)), min_bars_t=int(t[np.argmin(reader_writer)]))
    stops = np.flatnonzero(stop_mask)
    stop = int(stops[0]) if len(stops) else len(t)
    prefix = "wide-off-" if length == 512 else ("fine-off-" if meta["dx"] == .25 else "off-")
    off = family / (prefix + meta["case"] + ".csv")
    nominal_site = np.allclose(meta["cores"][0][1:], [0,24]) and np.isclose(meta["bars"][-1][0],-1.5)
    standard_partner = np.isclose(abs(meta["cores"][0][1]-meta["cores"][1][1]), length/2)
    off_at = control_depart(off) if nominal_site and standard_partner and off.exists() else None
    if path.stem in ("quiet-x-cw","quiet-x-ccw"):
        quiet_off = family / (path.stem.replace("quiet-x-", "quiet-off-") + ".csv")
        off_at = control_depart(quiet_off) if quiet_off.is_file() else None
    record.update(visits=visits(a, meta, stop, b, c, off_at), off20=off_at,
                  min_partner=float(min(dp)), branch_cut=int(t[stop]) if stop < len(t) else None,
                  min_energy=float(min(a[b+"_E"]/a[b+"_E"][0])))
    if meta["mode"] == "erased":
        record["site_visits"] = record["visits"]
        record["visits"] = []
        record["reference"] = "initial density-hole site"
    record["snapshots"] = {}
    selected = sorted({0,300,400,500,600,790,950,1400,1480,1800,2000,2400,3000,int(t[-1])})
    for tt in selected:
        if tt > t[-1] or tt not in t:
            continue
        i = int(np.searchsorted(t, tt))
        j = max(0, i - round(50/t[1]))
        record["snapshots"][str(tt)] = dict(d=float(d[i]), bar=coord(bar[i]), core=coord(core[i]),
                    speed=float(abs(a[b+"_vx"][i]+1j*a[b+"_vy"][i])),
                    radial_50=float((d[i]-d[j])/(t[i]-t[j])) if i>j else None,
                    J=float(a[b+"_L20"][i]), oval=float(a[b+"_alpha2"][i]))
    if meta["case"] == "mid1":
        sel = t >= 1400
        r = rel[sel]
        direction = (r[1:] + r[:-1]) / (abs(r[1:]) + abs(r[:-1]))
        bar_progress = float(np.sum((np.diff(bar[sel]) * direction.conj()).real))
        core_progress = float(-np.sum((np.diff(core[sel]) * direction.conj()).real))
        if abs(bar_progress + core_progress - (abs(r[-1]) - abs(r[0]))) > 1e-9:
            raise ValueError("Radial decomposition failed")
        late_t = t[sel]
        max_i = int(np.argmax(abs(r)))
        returned = np.flatnonzero((late_t > late_t[max_i]) & (abs(r) <= 10))
        j = a[b+"_L20"]
        record["flips"] = dict(initial=float(j[0]), first_peak=float(np.max(j[(t>=100)&(t<=450)])),
                               second_trough=float(np.min(j[(t>=480)&(t<=900)])))
        record["late"] = dict(minimum=float(min(abs(r))), maximum=float(max(abs(r))),
                         peak_time=int(late_t[max_i]), back_inside10=int(late_t[returned[0]]) if len(returned) else None,
                         bar_displacement=float(abs(bar[sel][-1] - bar[sel][0])),
                         core_displacement=float(abs(core[sel][-1] - core[sel][0])),
                         bar_progress=bar_progress, core_progress=core_progress,
                         min_step=float(np.min(np.diff(abs(r)))),
                         J_range=[float(np.min(a[b+"_L20"][sel])),float(np.max(a[b+"_L20"][sel]))])
    return record


def reference_check(new, old):
    a, ref = data(new), data(old)
    common, i, j = np.intersect1d(a["t"], ref["t"], return_indices=True)
    keys = {k:k for k in a.dtype.names if k in ref.dtype.names and k not in ("H","N","high_k","t")}
    for i_core, v in ((0,0),(2,1)):
        for axis in ("x","y"):
            src, dst = f"c{i_core}_{axis}", f"v{v}_{axis}"
            if src in a.dtype.names and dst in ref.dtype.names:
                keys[src]=dst
    diffs = {k:float(np.max(abs(a[k][i] - ref[v][j]))) for k,v in keys.items()}
    return dict(samples=len(common), end=int(common[-1]), max_abs=diffs)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", type=Path, default=HERE / "runs")
    ap.add_argument("--refs", type=Path, default=HERE / "reference")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    result = {p.stem:score(p,args.runs) for p in sorted(args.runs.glob("*.csv"))
              if p.with_suffix(".json").is_file()}
    comparisons = {}
    for path in sorted(args.refs.glob("*.csv")):
        name = path.stem.split("__")[0]
        own = args.runs / (name+".csv")
        if own.exists():
            comparisons[path.stem] = reference_check(own,path)
    cpu = {}
    for path in sorted((args.refs.parent / "checks").glob("*__double.csv")):
        own = args.runs / (path.stem.split("__")[0]+".csv")
        if own.is_file():
            cpu[path.stem] = reference_check(own,path)
    native = args.runs/"native-mid1.csv"
    if native.is_file():
        for name in ("fine-mid1","double-tail-mid1"):
            comp = args.runs/(name+".csv")
            if comp.is_file():
                cpu[name+"__native"] = reference_check(comp,native)
        comparisons["native-mid1__original"] = reference_check(native,args.refs/"fine-mid1__original.csv")
    for case in ("cw","ccw"):
        native_wide = args.runs/("wide-native-"+case+".csv")
        if native_wide.is_file():
            cpu["wide-"+case+"__native"] = reference_check(args.runs/("wide-"+case+".csv"),native_wide)
    args.out.write_text(json.dumps(dict(runs=result, neon_comparisons=comparisons, cpu_comparisons=cpu),
                                   indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
