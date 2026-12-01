"""Write the truth table, full-precision event ledger, and independent numerical checks."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from table_score import track,score,ROWS,ZEROS,OFFS
from experiment import HERE,STIR


def write_csv(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader();writer.writerows(rows)


def save_json(path,document):
    path.write_text(json.dumps(document,indent=2,allow_nan=False)+"\n")


def diff(a,b,signs):
    _,ia,ib=np.intersect1d(a["t"],b["t"],return_indices=True)
    ans={"through":int(a["t"][ia[-1]])}
    for key,s in signs.items():
        valid=np.isfinite(a[key][ia])&np.isfinite(b[key][ib])
        if valid.any():ans[key]=float(np.max(abs(a[key][ia][valid]-s*b[key][ib][valid])))
    return ans


def audit_sets(all_scores):
    base=HERE/"runs/base";fine=HERE/"refined/fine"
    b=lambda name:track(base/(name+".csv"))
    standard={"x":1,"y":1,"J28":1,"E28":1}
    parity={"x":-1,"y":1,"J28":-1,"E28":1,"fluidJ28":-1}
    a=b("cw-plus");mirror=b("mirror")
    checks={"true_mirror":diff(a,mirror,dict(parity,vx=-1,vy=1,fx=-1,fy=1,r=1)),
            "original_right":diff(a,np.genfromtxt(STIR/"six-flyby-spins/tracks/v20-right-on.csv",delimiter=",",names=True),standard),
            "reflected_archived_left":diff(b("ccw-minus"),np.genfromtxt(STIR/"six-flyby-spins/tracks/v20-left-on.csv",delimiter=",",names=True),parity),
            "extended_prefix":diff(b("ccw-plus"),track(HERE/"return-run/base/ccw-plus.csv"),standard),
            "extended_wide_prefix":diff(track(HERE/"refined/wide/cw-plus.csv"),
                                        track(HERE/"wide-return/wide/cw-plus.csv"),standard),
            "portable_weak_output":diff(b("cw-minus"),track(HERE/"portable/base/cw-minus.csv"),dict(standard,vx=1,vy=1))}
    checks["previous_fine_right"]=diff(track(fine/"cw-plus.csv"),
        np.genfromtxt(STIR/"six-flyby-spins/refinement/fine-v20-right.csv",delimiter=",",names=True),dict(standard,vx=1,vy=1))
    for p in sorted((HERE/"crosschecks").glob("direct-fine-*.npz")):
        name=p.stem.removeprefix("direct-fine-")
        with np.load(p,allow_pickle=False) as prefix:
            checks["fine_fft_"+name]=diff(prefix,track(fine/(name+".csv")),dict(standard,vx=1,vy=1,r=1))
    checks["wide_fft_return"]=diff(track(HERE/"return-run/wide/ccw-plus.csv"),track(HERE/"refined/wide/ccw-plus.csv"),dict(standard,vx=1,vy=1,r=1))
    for name,values in checks.items():
        for k,v in values.items():
            if k!="through" and v>2e-5:raise ValueError(f"{name} {k} disagreement {v}")
    coverage={}
    for key,folder in (("base",base),("fine",fine)):
        for case in ROWS:
            raw=json.loads((folder/(case+".json")).read_text());zero=json.loads((folder/(case+"-zero.json")).read_text())
            assert raw["density_sha256"]==zero["density_sha256"] and zero["density_error"]<2e-15
            assert len(raw["initial_raw"])==2 and zero["initial_raw"]==[]
            s=all_scores[key][case+"-zero"]
            assert s["cores_max"]==0
            coverage[key+" "+case]={"density_sha256":raw["density_sha256"],"erasure_error":zero["density_error"],
                                     "maximum_erased_winding_count":s["cores_max"]}
    checks["density_matched_controls"]=coverage
    return checks


def metal_checks():
    """Benchmark the wide-grid GPU check against independent double trajectories."""
    metrics={"x":1,"y":1,"vx":1,"vy":1,"r":1,"J28":1,"E28":1}
    comparisons={}
    for name,ref,hardware,control in [
            ("wide_delayed_return","wide-return/wide","crosschecks/metal/wide","refined/wide"),
            ("fine_weak_spin","refined/fine","crosschecks/metal/fine","runs/base"),
            ("widefine_first_five","crosschecks/rows/widefine","refined/widefine","refined/widefine")]:
        case="cw-minus" if name=="fine_weak_spin" else "cw-plus"
        a=HERE/ref/(case+".csv");b=HERE/hardware/(case+".csv")
        comparisons[name]=diff(track(a),track(b),metrics)
        if name=="widefine_first_five":
            assert comparisons[name]["J28"]<.003 and comparisons[name]["r"]<.001
            continue
        off=HERE/control/(case+"-off.csv")
        sa=score(a,off); sb=score(b,off)
        if name=="fine_weak_spin":
            err={}
            for radius in ("15","25","30"):
                ea=sa["out"][radius];eb=sb["out"][radius]
                assert np.sign(ea["J28"])==np.sign(eb["J28"])
                err[radius]={"J28":abs(ea["J28"]-eb["J28"]),"time":abs(ea["t"]-eb["t"])}
                assert err[radius]["J28"]<.05 and err[radius]["time"]<3
            comparisons[name]["event_errors"]=err
        else:
            qa=sa["visits"][1]["qualification"];qb=sb["visits"][1]["qualification"]
            assert abs(qa-qb)<=30
            comparisons[name]["double_qualification"]=qa
            comparisons[name]["gpu_qualification"]=qb
        comparisons[name]["gpu_relative_H_drift"]=sb["H_drift"]
        comparisons[name]["gpu_relative_N_drift"]=sb["N_drift"]
    return comparisons


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE)
    p.add_argument("--primary-only",action="store_true",help="Score the double runs before adding the fine doubled-box check.")
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    tables={};crossings=[];budgets=[];closures={}
    base_folder=HERE/"runs/base"
    locations=[("base",base_folder,ROWS+ZEROS+OFFS+("mirror",)),
               ("fine",HERE/"refined/fine",ROWS+ZEROS+("ccw-plus-off",)),
               ("wide",HERE/"refined/wide",ROWS+("ccw-plus-off","cw-plus-off")),
               ("return_base",HERE/"return-run/base",("ccw-plus",)),
               ("return_wide",HERE/"wide-return/wide",("cw-plus",))]
    if not args.primary_only:
        locations.append(("widefine",HERE/"refined/widefine",ROWS+("cw-plus-off","ccw-plus-off")))
    for label,folder,cases in locations:
        tables[label]={}
        for case in cases:
            data=folder/(case+".csv")
            control_folder={"return_base":base_folder,"return_wide":HERE/"refined/wide"}.get(label,folder)
            off=control_folder/(case+"-off.csv")
            s=score(data,off if case in ROWS else None)
            tables[label][case]=s
            assert s["H_drift"]<.002 and s["N_drift"]<(5e-6 if label=="widefine" else 1e-8)
            if s["charge"]:assert s["cores_min"]==s["cores_max"]==2
            paths={"disk":folder/"ledger"/(case+".csv"),"lab":folder/"lab-ledger"/(case+".csv")}
            ledgers={tag:np.atleast_1d(np.genfromtxt(f,delimiter=",",names=True)) for tag,f in paths.items() if f.exists()}
            for system,arr in ledgers.items():
                closures[f"{label}/{case}/{system}"]={k:float(max(abs(arr[k]))) for k in ("close_bar","close_fluid")}
                assert max(closures[f"{label}/{case}/{system}"].values())<3e-6
            events=[]
            for radius in (15,25,30):
                e=s["out"][str(radius)]
                crossings.append(dict(mesh=label,case=case,reference="signed near core" if s["charge"] else "initial hole site",
                                      radius=radius,reached=int(e is not None),t=e["t"] if e else None,
                                      J16=e["J16"] if e else None,J28=e["J28"] if e else None,J36=e["J36"] if e else None,
                                      deflection_lab_deg=e["lab_deg"] if e else None,
                                      deflection_core_frame_deg=e["relative_deg"] if e else None,
                                      momentum_deflection_deg=e["P_deg"] if e else None,
                                      first_pass=s["status"],second_qualification=s["visits"][1]["qualification"] if len(s["visits"])>1 else None))
                if e:events.append(("outward crossing",radius,e["ledger_t"]))
            if ledgers and any(v["qualification"] is not None for v in s["visits"]):
                a=track(data)
                for v in s["visits"]:
                    t=v["qualification"]
                    if t is not None:
                        events.append(("capture qualified",float(a["r"][t]),t))
                        events.append(("end of captured visit",float(a["r"][v["last"]]),v["last"]))
            for kind,radius,j in events:
                for tag,arr in ledgers.items():
                    if j>len(arr):continue
                    v=arr[j-1];assert v["t"]==j
                    whole=tag=="lab"; ds="_lab" if whole else ""
                    budgets.append(dict(mesh=label,case=case,frame=tag,event=kind,radius=radius,integer_t=j,
                        D_bar=v["D_bar"+ds],D_fluid=v["D_fluid"+ds],minus_D_fluid=-v["D_fluid"+ds],
                        I_bar=v["interaction_bar"],I_fluid=v["interaction_fluid"],minus_I_fluid=-v["interaction_fluid"],
                        pair_residual=v["interaction_bar"]+v["interaction_fluid"],
                        self_bar=v["self_bar"],self_fluid=v["self_fluid"],drift_bar=v["drift_bar"],drift_fluid=v["drift_fluid"],
                        aperture_bar=0. if whole else v["aperture_bar"],aperture_fluid=0. if whole else v["aperture_fluid"],
                        closure_bar=v["close_bar"],closure_fluid=v["close_fluid"]))
    checks=audit_sets(tables);checks["maximum_balance_residual_by_run"]=closures
    if not args.primary_only:checks["metal_precision_crosschecks"]=metal_checks()
    save_json(args.output/"scores.json",tables);save_json(args.output/"audit.json",checks)
    write_csv(args.output/"readouts.csv",crossings);write_csv(args.output/"angular-ledger.csv",budgets)
    print(f"{len(crossings)} event rows, {len(budgets)} angular budgets, {len(closures)} closure checks")
    print("max absolute stored-balance error",max(max(q.values()) for q in closures.values()))


if __name__=="__main__":main()
