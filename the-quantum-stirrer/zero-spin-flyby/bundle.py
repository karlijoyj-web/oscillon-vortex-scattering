"""Bundle the measured spin test with its releases, solvers and sealed source."""
import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

HERE=Path(__file__).resolve().parent
STIR=HERE.parent


def sources():
    shared=["stir.py","coupled.c","follow.py","flyby/flyby.py","flyby/measure.py","flyby/batch.py",
            "body-spin/spin.py","inputs/base.npz","inputs/fine.npz","inputs/wide.npz",
            "flyby/tracks/v20-right.npz","six-flyby-spins/refinement/launches/v20-right.npz",
            "fast-spin-table/return-run/launches/v20-right-wide.npz","fast-spin-table/experiment.py",
            "fast-spin-table/table_score.py","fast-spin-table/rowfft.py","fast-spin-table/rowfft.c",
            "fast-spin-table/ledger.py","fast-spin-table/ledger.c","fast-spin-table/scores.json",
            "fast-spin-table/runs/base/cw-plus.csv"]
    own=["CALL.md","RESULT.md","standing.py","score_standing.py","impulse.py","figure.py","bundle.py",
         "scores.json","readouts.csv","standing-spin.png"]
    paths=[STIR.parent/"neon-pinwheel-check/CALL.md",*[STIR/p for p in shared],*[HERE/p for p in own]]
    paths.extend((HERE/"checks").glob("*-ledger.csv"))
    for suffix in ("*.csv","*.json"):
        paths.extend((HERE/"runs").rglob(suffix))
    return sorted(paths)


def add(archive,name,blob,store=False):
    item=ZipInfo(name,(2026,12,1,10,57,0))
    item.compress_type=ZIP_STORED if store else ZIP_DEFLATED
    item.external_attr=0o100644<<16
    archive.writestr(item,blob)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("output",type=Path)
    args=parser.parse_args()
    manifest=[]
    with ZipFile(args.output,"x") as z:
        for p in sources():
            data=p.read_bytes();member=p.relative_to(STIR.parent).as_posix()
            add(z,member,data,p.suffix in (".npz",".png"))
            manifest.append(sha256(data).hexdigest()+"  "+member)
        add(z,"MANIFEST.sha256",("\n".join(manifest)+"\n").encode())
    print(len(manifest),"checksummed files",args.output.stat().st_size,"bytes")
