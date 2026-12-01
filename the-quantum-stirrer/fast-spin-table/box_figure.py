"""Compare the two sensitive rows using their measured trajectories."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from experiment import HERE
from table_score import track,score


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=HERE/"box-check.png")
    args=ap.parse_args()
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.labelcolor":"#25333b","xtick.color":"#45535c","ytick.color":"#45535c",
                         "axes.edgecolor":"#86939b","savefig.dpi":160})
    styles=[("128 box · original grid","#3d597f","-",1.9),("128 box · fine grid","#557fa7","--",1.7),
            ("256 box · original grid","#a24a1e","-",1.9),("256 box · fine grid","#cc7735","--",1.7)]
    roots=[HERE/"runs/base",HERE/"refined/fine",HERE/"refined/wide",HERE/"refined/widefine"]
    fig,axes=plt.subplots(2,2,figsize=(11.2,7.8),gridspec_kw={"width_ratios":[1.23,1]})
    fig.subplots_adjust(left=.08,right=.97,bottom=.13,top=.85,wspace=.25,hspace=.55)
    for row,spin in enumerate(("cw","ccw")):
        ax,bx=axes[row]
        for k,(_,color,ls,lw) in enumerate(styles):
            positive=spin+"-plus"
            loc=roots[k]
            if spin=="ccw" and k==0:loc=HERE/"return-run/base"
            if spin=="cw" and k==2:loc=HERE/"wide-return/wide"
            fp=loc/(positive+".csv")
            a=track(fp);valid=a["valid"].astype(bool);v=a[valid]
            s=score(fp,roots[k]/(positive+"-off.csv"))
            ax.plot(v["t"],v["r"],color=color,ls=ls,lw=lw)
            for visit in s["visits"]:
                t=visit["qualification"]
                if t is not None:ax.scatter(t,v["r"][t],marker="D",s=48,color=color,edgecolor="white",linewidth=.6,zorder=6)
            if s["end"]>s["valid_to"]:
                ax.scatter(v["t"][-1],v["r"][-1],marker="x",s=48,color=color,zorder=7)
            fq=roots[k]/(spin+"-minus.csv");c=track(fq);q=score(fq)
            c=c[(c["t"]>=q["exit"]-1)&(c["valid"]>0)]
            if q["out"]["30"]:c=c[c["t"]<=q["out"]["30"]["ledger_t"]]
            bx.plot(c["r"],c["J28"],color=color,ls=ls,lw=lw)
            for rad in ("25","30"):
                e=q["out"][rad]
                if e:bx.scatter(float(rad),e["J28"],s=28,color=color,edgecolors="white",linewidths=.5,zorder=7)
        ax.axhspan(0,15,color="#2e6780",alpha=.05)
        for rr in (15,25):ax.axhline(rr,color="#71818a",lw=.8,ls=":",zorder=0)
        ax.text(3170,25.6,"25-unit readout",ha="right",va="bottom",color="#53616a",fontsize=9)
        ax.set(xlim=(0,3220),ylim=(0,39),xlabel="Time",ylabel="Bar–core separation")
        ax.set_title(spin.upper()+" bar  ×  +1 vortex",loc="left",fontweight="bold",fontsize=14,pad=8)
        bx.axhline(0,color="#43535c",lw=1);bx.axvline(25,color="#86939b",lw=.8,ls=":")
        bx.set(xlim=(14.6,30.5),xlabel="Outbound bar–core separation",ylabel="Intrinsic angular momentum",xticks=[15,20,25,30])
        bx.set_title(spin.upper()+" bar  ×  −1 vortex",loc="left",fontweight="bold",fontsize=14,pad=8)
    fig.suptitle("Changing the box changes which bar comes back",x=.08,y=.995,ha="left",fontsize=21,fontweight="bold")
    fig.legend(handles=[Line2D([],[],color=c,ls=ls,lw=2.4,label=name) for name,c,ls,_ in styles],
               loc="upper left",ncol=4,frameon=False,bbox_to_anchor=(.071,.947),fontsize=10)
    fig.text(.08,.035,"◆  Capture rule met     ×  Distant-partner cutoff",fontsize=10,color="#53616a")
    fig.text(.585,.035,"Dots mark radii 25 and 30. Positive spin is CCW.",fontsize=10,color="#53616a")
    fig.savefig(args.output,facecolor="white",metadata={"Software":"Matplotlib"});plt.close(fig)


if __name__=="__main__":main()
