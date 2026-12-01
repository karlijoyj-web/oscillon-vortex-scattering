"""Run the six prespecified first-passage geometries and matched controls."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GEOMETRIES = [(v, b) for v in (.05,.11,.20) for b in (8,-8)]


def label(speed, offset):
    return f"v{round(speed*100):02d}-{'right' if offset>0 else 'left'}"


def run_one(args):
    command, log = args
    with log.open("x") as stream:
        subprocess.run([sys.executable, str(HERE/"flyby.py"), *map(str,command)],
                       stdout=stream, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ,"OPENBLAS_NUM_THREADS":"1","VECLIB_MAXIMUM_THREADS":"1"})


def batch(root, jobs):
    root.mkdir(parents=True,exist_ok=False)
    preps=[]
    shots=[]
    for v,b in GEOMETRIES:
        name=label(v,b)
        launch=root/(name+".npz")
        preps.append((["prepare","base",v,b,launch],root/(name+"-prep.log")))
        for mode in (["on","off","erased"] if (v,b)==(.11,8) else ["on","off"]):
            stem=f"{name}-{mode}"
            shots.append((["run",launch,root/(stem+".csv"),mode],root/(stem+".log")))
    with ThreadPoolExecutor(jobs) as pool:
        list(pool.map(run_one,preps))
        # Start all six coupled cases early enough to branch the numerical cross-check.
        shots.sort(key=lambda item: 0 if item[0][-1]=="on" else 1)
        list(pool.map(run_one,shots))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--jobs",type=int,default=5)
    a=p.parse_args()
    batch(a.root.resolve(),a.jobs)
