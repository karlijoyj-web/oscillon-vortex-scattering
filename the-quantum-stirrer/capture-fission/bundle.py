"""Collect the fission replay or assemble a review tree from verified scattering studies."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
STIR = HERE.parent
ARCHIVES = (("flyby", "flyby-replay.zip"), ("fast-spin-table", "fast-bar-replay.zip"),
            ("zero-spin-flyby", "zero-spin-replay.zip"), ("late-gauntlet", "late-gauntlet-replay.zip"))
SOURCES = ("inputs/fine.npz","inputs/wide.npz","stir.py","follow.py","flyby/flyby.py",
           "flyby/batch.py","flyby/measure.py","body-spin/spin.py","fast-spin-table/rowfft.py",
           "fast-spin-table/experiment.py","late-gauntlet/trace.py","late-gauntlet/parallel.c",
           "late-gauntlet/parallel_step.py")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def store(files, name, data):
    path = PurePosixPath(name)
    if path.is_absolute() or ".." in path.parts or not name:
        raise ValueError("Unsafe archive member")
    if name in files and files[name] != data:
        raise ValueError(f"Conflicting versions of {name}")
    files[name] = data


def write_archive(path, files):
    lines = [f"{digest(data)}  {name}" for name, data in sorted(files.items())]
    members = {**files, "MANIFEST.sha256":("\n".join(lines) + "\n").encode()}
    with ZipFile(path, "x") as archive:
        for name, data in sorted(members.items()):
            info = ZipInfo(name, (2026, 12, 1, 14, 28, 0))
            info.external_attr = 0o100644 << 16
            info.compress_type = ZIP_STORED if Path(name).suffix in (".npz",".png",".mp4") else ZIP_DEFLATED
            archive.writestr(info, data)
    return len(files)


def fission_files():
    files = {f"the-quantum-stirrer/{name}":(STIR/name).read_bytes() for name in SOURCES}
    study = ("run.py","islands.py","score.py","render.py","bundle.py","RESULT.md","REPLAY.md",
             "scores.json","two-spins.png","one-vortex-two-spins.mp4")
    paths = [HERE / name for name in study]
    paths += sorted((HERE/"reference").glob("*"))
    runs = ("base-cw","base-ccw","fine-cw","fine-ccw","wide-cw","wide-ccw","off","erased")
    for case in runs:
        paths.extend(HERE/"runs"/case/name for name in ("trace.csv","release.json","probes.csv"))
        if case.startswith("fine"):
            paths.append(HERE/"runs"/case/"frames.npz")
    for path in paths:
        store(files, f"the-quantum-stirrer/{path.relative_to(STIR).as_posix()}", path.read_bytes())
    return files


def original_members(path):
    with ZipFile(path) as archive:
        if archive.testzip() is not None:
            raise ValueError(f"CRC failure in {path.name}")
        if "MANIFEST.sha256" in archive.namelist():
            manifest = "MANIFEST.sha256"
            hashes = {name:h for h,name in (line.split("  ",1) for line in
                      archive.read(manifest).decode().splitlines())}
        else:
            manifest = "manifest.json"
            hashes = json.loads(archive.read(manifest))
        if set(hashes) != set(archive.namelist()) - {manifest}:
            raise ValueError(f"Incomplete source manifest in {path.name}")
        for name, expected in hashes.items():
            data = archive.read(name)
            if digest(data) != expected:
                raise ValueError(f"Invalid source hash for {name}")
            yield name, data


def review_files(fission):
    files = {}
    receipts = []
    for path in [*(STIR/d/n for d,n in ARCHIVES), fission]:
        receipts.append(f"{digest(path.read_bytes())}  {path.name}")
        for name, data in original_members(path):
            if name.startswith("stirrer/"):
                name = "the-quantum-stirrer/" + name.removeprefix("stirrer/")
            if name == "neon-pinwheel-check/CALL.md":
                # The original note covers two studies. Reprint only its two numerical call lines.
                lines = [s for s in data.decode().splitlines() if s.startswith("- around ")]
                if len(lines) != 2:
                    raise ValueError("The prediction excerpt no longer has two numerical ranges.")
                data = ("# Sealed ranges for the standing bar\n\n"
                        "Excerpt from the Dec 1 prediction by Claude Opus 5.5, sealed at 0a646c4e. "
                        "The ranges apply at the first outward crossing of radius 15.\n\n"
                        + "\n".join(lines) + "\n\nFull source SHA-256 "
                        + digest(data) + ".\n").encode()
            store(files, name, data)
    files["README.md"] = (HERE/"PACKAGE.md").read_bytes()
    files["SOURCE-ARCHIVES.sha256"] = ("\n".join(receipts)+"\n").encode()
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["fission","review"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--fission", type=Path, default=HERE/"capture-fission-replay.zip")
    args = parser.parse_args()
    sources = fission_files() if args.kind == "fission" else review_files(args.fission)
    count = write_archive(args.out, sources)
    print(count, "files", args.out.stat().st_size, "bytes", digest(args.out.read_bytes()))
