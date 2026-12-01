"""Bundle the existing solver, source bar slices, flyby measurements and replay assets."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

HERE=Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def files():
    parent=HERE.parent
    shared=[parent/name for name in ("coupled.c","stir.py","follow.py")]
    shared.extend(parent/"inputs"/(mesh+".npz") for mesh in ("base","fine","wide"))
    local=[HERE/name for name in ("CALL.md","RESULT.md","flyby.py","batch.py","measure.py","audit.py",
          "visuals.py","pack.py","launches.json","six-scores.json","audit.json","six-flybys.png","vortex-view.png","the-flyby.mp4")]
    tracks=sorted((HERE/"tracks").glob("*.csv"))
    checks=sorted((HERE/"checks").glob("*.csv"))
    if len(tracks)!=13 or len(checks)!=7:
        raise ValueError(f"Unexpected number of measurement files: {len(tracks)}, {len(checks)}")
    paths=shared+local+tracks+checks+[HERE/"checks/film-frames.npz"]
    return {str(Path("stirrer")/p.relative_to(parent)):p for p in paths}


def pack(out):
    paths=files()
    hashes={key:digest(p) for key,p in sorted(paths.items())}
    with zipfile.ZipFile(out,"x",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as archive:
        for key,p in paths.items():
            archive.write(p,key,compress_type=zipfile.ZIP_STORED if p.suffix in (".npz",".png",".mp4") else zipfile.ZIP_DEFLATED)
        archive.writestr("manifest.json",json.dumps(hashes,indent=2)+"\n")
    return len(hashes)


def verify(path):
    folder=Path(tempfile.mkdtemp(prefix="oscillon-flyby-replay-"))
    with zipfile.ZipFile(path) as archive:
        names=archive.namelist()
        if any(Path(s).is_absolute() or ".." in Path(s).parts for s in names):
            raise ValueError("Unsafe archive member")
        expected=json.loads(archive.read("manifest.json"))
        if set(names)!=(set(expected)|{"manifest.json"}) or len(names)!=len(expected)+1:
            raise ValueError("Manifest and archive differ")
        archive.extractall(folder)
    for key,sha in expected.items():
        if digest(folder/key)!=sha:
            raise ValueError(f"Hash mismatch in {key}")
    run=folder/"stirrer/flyby"
    def python(*args):
        subprocess.run([sys.executable,*map(str,args)],cwd=run,check=True)
    python("measure.py","tracks","--out","replayed-scores.json")
    python("audit.py","--out","replayed-audit.json")
    python("visuals.py","tracks","--plot","replayed.png","--film","replayed.mp4","--frames","checks/film-frames.npz",
           "--orbits","replayed-orbits.png")
    python("flyby.py","prepare","base",".11","8","fresh-launch.npz")
    python("flyby.py","run","fresh-launch.npz","fresh-reference.csv","on","--reference","--end","20")
    for new,old in [("replayed-scores.json","six-scores.json"),("replayed-audit.json","audit.json"),
                    ("replayed.png","six-flybys.png"),("replayed-orbits.png","vortex-view.png"),("replayed.mp4","the-flyby.mp4"),
                    ("fresh-reference.csv","checks/v11-right-reference.csv")]:
        if digest(run/new)!=digest(run/old):
            raise ValueError(f"Replay differs: {new}")
    return dict(files=len(expected),archive_sha256=digest(path),scores_exact=True,audit_exact=True,
                both_images_exact=True,film_exact=True,fresh_portable_launch_exact=True,folder=str(folder))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    if args.verify:
        print(json.dumps(verify(args.archive.resolve()),indent=2))
    else:
        print("Packed",pack(args.archive),"files.")
