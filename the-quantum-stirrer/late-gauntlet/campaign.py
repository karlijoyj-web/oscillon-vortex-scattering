"""Rebuild a selected family of independent trajectories in a new directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROWS = ("cw", "ccw", "absent", "presence")
RUNS = {
    "original": [(case, case, []) for case in ROWS] +
                [("coarse-mid1", "mid1", ["--end", "2400"]),
                 ("bare", "bare", ["--end", "600", "--sample", "10"])],
    "wide": [("wide-" + case, case, ["--length", "512"]) for case in ROWS],
    "wide-native": [("wide-native-" + case, case, ["--length", "512", "--threads", "4"])
                    for case in ("cw","ccw")],
    "off": [("off-" + case, case, ["--mode", "off", "--end", "900"]) for case in ROWS],
    "wide-off": [("wide-off-" + case, case,
                  ["--mode", "off", "--length", "512", "--end", "900"]) for case in ROWS],
    "fine-off": [("fine-off-" + case, case,
                 ["--mode", "off", "--dx", ".25", "--metal", "--end", "900"]) for case in ROWS],
    "fine-erased": [("fine-erased-" + case, case,
                    ["--mode", "erased", "--dx", ".25", "--metal", "--end", "1480"])
                    for case in ("cw","ccw")],
    "quiet-x": [("quiet-x-" + name, "absent", ["--site", x, "24"])
                for name, x in (("cw", "-1.92"), ("a", "-1.55"), ("b", "-1.175"),
                                ("c", "-0.8025"), ("ccw", "-0.43"))],
    "quiet-bracket": [("quiet-bracket-" + name, "absent", ["--site", x, "24"])
                      for name,x in (("76","-0.76"),("68","-0.68"),("60","-0.60"),("52","-0.52"))],
    "quiet-off": [("quiet-off-" + name, "absent",
                   ["--site", x, "24", "--mode", "off", "--end", "900", "--metal"])
                  for name,x in (("cw","-1.92"),("ccw","-0.43"))],
    "quiet-xy": [
        ("quiet-literal-cw", "absent", ["--site", "-2.13", "18.53"]),
        ("quiet-literal-ccw", "absent", ["--site", "-0.63", "17.91"]),
        ("quiet-offset-cw", "absent", ["--site", "-1.92", "25.34"]),
        ("quiet-offset-ccw", "absent", ["--site", "-0.43", "24.72"])],
    "lane": [("lane-left", "absent", ["--lane", "-2"]),
             ("lane-right", "absent", ["--lane", "-1"])],
    "fine": [("fine-" + case, case, ["--dx", ".25", "--metal"]) for case in ROWS],
    "fine-mid1": [("fine-mid1", "mid1", ["--dx", ".25", "--metal", "--end", "2400"])],
    "native-mid1": [("native-mid1", "mid1", ["--dx", ".25", "--threads", "6", "--end", "2400"])],
    "dt-checks": [
        ("equal-step-mid1", "mid1", ["--dt", ".0125", "--metal", "--end", "2400"]),
        ("half-fine-mid1", "mid1", ["--dx", ".25", "--dt", ".00625", "--metal", "--end", "2400"]),
        ("double-tail-mid1", "mid1", ["--dx", ".25", "--metal", "--cpu-after", "1400",
                                     "--threads", "6", "--end", "2400"])],
    "fixed-partner": [("fixed-" + case, case, ["--length", "512", "--partner", "128"])
                      for case in ("cw", "ccw")],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("families", nargs="+", choices=RUNS)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--metal", action="store_true", help="Select compensated Metal for each row")
    ap.add_argument("--recorded", action="store_true", help="Use the backend in each archived row's JSON")
    ap.add_argument("--select", nargs="+", help="Run only the named output rows")
    args = ap.parse_args()
    rows = [row for family in args.families for row in RUNS[family]]
    if args.select:
        unavailable = set(args.select) - {name for name, _, _ in rows}
        if unavailable:
            ap.error(f"Rows outside the requested families: {sorted(unavailable)}")
        rows = [row for row in rows if row[0] in args.select]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")

    def evolve(row):
        name, case, options = row
        cmd = [sys.executable, str(HERE / "trace.py"), case, str(args.out / (name + ".csv")),
               "--cache", str(args.cache), *options]
        metal = args.metal
        if args.recorded:
            engine = json.loads((HERE/"runs"/(name+".json")).read_text())["engine"]
            metal = engine.startswith("MetalStep")
        if metal and "--metal" not in cmd:
            cmd.append("--metal")
        subprocess.run(cmd, check=True, env=env)
        print(name, "complete", flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(evolve, rows))


if __name__ == "__main__":
    main()
