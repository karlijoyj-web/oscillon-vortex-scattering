"""Repeat T1D_mid1 with Neon's unmodified double-precision solver."""
import argparse
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out",type=Path)
    ap.add_argument("--dx",type=float,choices=[.5,.25],default=.25)
    ap.add_argument("--end",type=int,default=2400)
    args=ap.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    if args.out.exists() or args.end % 10:
        raise ValueError("Use a new output path and an endpoint on the 10-unit sampling grid")
    dt=.0125 if args.dx==.25 else .05
    source=HERE.parent/"inputs"/("fine.npz" if args.dx==.25 else "wide.npz")
    with TemporaryDirectory(dir=args.out.parent) as scratch:
        scratch=Path(scratch)
        fields=scratch/"bar.bin"
        with np.load(source) as a, fields.open("xb") as out:
            out.write(struct.pack("=id",len(a["phi"]),float(a["L"])))
            for k in ("phi","pi"):
                out.write(np.asarray(a[k],dtype="=f8").tobytes())
        binary=scratch/"neon-solver"
        subprocess.run(["clang","-O3","-framework","Accelerate",str(HERE/"reference/neon-catalytic.c"),
                        "-o",str(binary)],check=True)
        result=scratch/"direct.csv"
        subprocess.run([str(binary.resolve()),"--bin",str(fields),"--n",str(round(256/args.dx)),
                  "--L","256","--dt",str(dt),"--end",str(args.end),"--sample","10","--mode","on",
                  "--bar","12,-60,.28,-1","--pair","1,0,-24,-128,-24",
                  "--pair","-1,-15,26,113,26","--out",str(result)],check=True)
        result.rename(args.out)


if __name__=="__main__":
    main()
