"""Self-contained measurements, rendering inputs, solver source, and checksum manifest."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_STORED,ZIP_DEFLATED

HERE=Path(__file__).resolve().parent
STIR=HERE.parent


def sources():
    essential=["stir.py","follow.py","coupled.c","flyby/flyby.py","flyby/measure.py","flyby/batch.py","body-spin/spin.py",
               "flyby/tracks/v20-right.npz","inputs/wide.npz","inputs/fine.npz","six-flyby-spins/refinement/launches/v20-right.npz",
               "six-flyby-spins/refinement/fine-v20-right.csv","six-flyby-spins/tracks/v20-right-on.csv",
               "six-flyby-spins/tracks/v20-left-on.csv"]
    files=[STIR/name for name in essential]
    primary=["CALL.md","RETURN.md","WIDE_RETURN.md","RESULT.md","REPLAY.md","experiment.py","ledger.c","ledger.py","lab_ledger.py",
             "rowfft.c","rowfft.py","metal_step.py","metal_step.metal","prepare_widefine.py",
             "table_score.py","film.py","box_figure.py","results.py","package.py",
             "truth-table.mp4","truth-table.png","box-check.png","scores.json","audit.json","readouts.csv","angular-ledger.csv"]
    files.extend(HERE/s for s in primary)
    for name in ["runs/base","refined/fine","refined/wide","return-run/base","return-run/wide","return-run/launches",
                 "wide-return/wide","refined/widefine","portable/base","crosschecks"]:
        for f in (HERE/name).rglob("*"):
            if not f.is_file() or f.suffix not in (".csv",".json",".npz") or "-T3." in f.name:continue
            if f.name=="v20-right-widefine.npz":continue
            if f.name.endswith("-frames.npz") and (name=="portable/base" or (name=="runs/base" and f.name=="ccw-plus-frames.npz")):continue
            files.append(f)
    return sorted(set(files))


def record(archive,name,data,method):
    member=ZipInfo(name,(2026,12,1,9,2,0));member.compress_type=method
    member.external_attr=0o100644<<16
    archive.writestr(member,data)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args=parser.parse_args();hashed=[]
    with ZipFile(args.out,"x") as archive:
        for f in sources():
            data=f.read_bytes()
            name=(Path(STIR.name)/f.relative_to(STIR)).as_posix()
            method=ZIP_STORED if f.suffix in {".npz",".png",".mp4"} else ZIP_DEFLATED
            record(archive,name,data,method)
            hashed.append(hashlib.sha256(data).hexdigest()+"  "+name)
        record(archive,"MANIFEST.sha256",("\n".join(hashed)+"\n").encode(),ZIP_DEFLATED)
    print(len(hashed),"checksummed files,",args.out.stat().st_size,"bytes")


if __name__=="__main__":main()
