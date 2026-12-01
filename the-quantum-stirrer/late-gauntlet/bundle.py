"""Package just the measurements, their sources, and the instructions for replay."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo
from campaign import RUNS

HERE=Path(__file__).resolve().parent
STIR=HERE.parent


def add(archive,name,content,method):
    item=ZipInfo(name,(2026,12,1,11,27,0))
    item.external_attr=0o100644 << 16
    item.compress_type=method
    archive.writestr(item,content)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    inherited=("inputs/wide.npz","inputs/fine.npz","coupled.c","stir.py","follow.py",
               "flyby/flyby.py","flyby/measure.py","flyby/batch.py","body-spin/spin.py",
               "fast-spin-table/rowfft.c","fast-spin-table/rowfft.py","fast-spin-table/experiment.py",
               "fast-spin-table/metal_step.py","fast-spin-table/metal_step.metal")
    own=("trace.py","score.py","figure.py","campaign.py","exact_mid1.py","bundle.py","parallel.c",
         "parallel_step.py","RESULT.md","REPLAY.md","scores.json","double-flip-late.png",
         "reader-scattering.png")
    paths=[STIR/n for n in inherited]+[HERE/n for n in own]
    for root in ("runs","reference","checks"):
        paths.extend(p for p in (HERE/root).glob("*") if p.suffix in (".csv",".json",".c"))
    if list((HERE/"runs").glob("*.partial")):
        raise RuntimeError("An independent run is still in progress")
    expected={name for family in RUNS.values() for name,_,_ in family}
    actual={p.stem for p in (HERE/"runs").glob("*.csv")}
    if actual!=expected or any(not (HERE/"runs"/(name+".json")).is_file() for name in expected):
        raise ValueError(f"Trace inventory differs: {sorted(expected ^ actual)}")
    manifest=[]
    with ZipFile(args.out,"x") as archive:
        for p in sorted(paths):
            name=f"{STIR.name}/{p.relative_to(STIR).as_posix()}"
            content=p.read_bytes()
            method=ZIP_STORED if p.suffix in (".npz",".png") else ZIP_DEFLATED
            add(archive,name,content,method)
            manifest.append(f"{hashlib.sha256(content).hexdigest()}  {name}")
        add(archive,"MANIFEST.sha256",("\n".join(manifest)+"\n").encode(),ZIP_DEFLATED)
    print(f"{len(manifest)} files, {args.out.stat().st_size:,} bytes")


if __name__=="__main__":
    main()
