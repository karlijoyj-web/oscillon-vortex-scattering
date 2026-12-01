"""Compare the three incoming spins and show when the standing bar acquires spin."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from standing import HERE
from table_score import track


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores",type=Path,default=HERE/"scores.json")
    parser.add_argument("--output",type=Path,default=HERE/"standing-spin.png")
    args=parser.parse_args()
    data=json.loads(args.scores.read_text())
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.edgecolor":"#82919a","axes.labelcolor":"#283941",
                         "xtick.color":"#4c5d64","ytick.color":"#4c5d64","savefig.dpi":160})
    fig,(readout,history)=plt.subplots(1,2,figsize=(10.9,4.75),gridspec_kw={"width_ratios":[1,1.28]})
    fig.subplots_adjust(left=.073,right=.975,bottom=.23,top=.75,wspace=.21)
    colors={"plus":"#087a77","minus":"#ae5b24"}
    for case,color in colors.items():
        lo,hi=data["runs"]["base"][case]["range"]
        readout.add_patch(Rectangle((.75,lo),.50,hi-lo,color=color,alpha=.14,linewidth=0))
        for grid,offset,ls in (("base",-.047,"-"),("fine",.047,"--")):
            s=data["runs"][grid][case]
            ref=data["rotating_reference"][grid]
            y=[ref["cw-"+case],s["out"]["15"]["J28"],ref["ccw-"+case]]
            readout.scatter(np.arange(3)+offset,y,s=48,facecolor=color if grid=="base" else "white",
                            edgecolor=color,linewidth=1.5,zorder=6)
            a=track(HERE/"runs"/grid/(case+".csv"))
            last=s["out"]["25"] or s["out"]["15"]
            a=a[:last["ledger_t"]+1]
            history.plot(a["t"],a["J28"],ls,color=color,lw=1.6)
            for radius,marker in (("15","o"),("25","s")):
                e=s["out"][radius]
                if e:
                    history.scatter(e["t"],e["J28"],marker=marker,s=43,
                                    facecolor=color if grid=="base" else "white",
                                    edgecolor=color,linewidth=1.15,zorder=6)
    for a in (readout,history):
        a.axhline(0,color="#64737b",lw=.8,zorder=0)
        a.set_ylabel("Intrinsic bar angular momentum")
        a.yaxis.grid(True,color="#acb5b9",alpha=.18,lw=.7)
    readout.set(xlim=(-.43,2.43),ylim=(-4.1,23),xticks=[0,1,2],xticklabels=["CW","Zero","CCW"],
                xlabel="Spin at launch")
    readout.set_title("First outward crossing of 15",loc="left",fontsize=14,fontweight="bold",pad=9)
    history.set_title("Spin acquired during the flyby",loc="left",fontsize=14,fontweight="bold",pad=9)
    history.set_xlabel("Time")
    fig.suptitle("What the vortex does to a bar that starts with zero spin",x=.073,y=.99,ha="left",
                 fontsize=19,fontweight="bold")
    handles=[Line2D([],[],color=colors["plus"],lw=3,label="+1 vortex"),
             Line2D([],[],color=colors["minus"],lw=3,label="−1 vortex"),
             Line2D([],[],color="#43535c",marker="o",lw=1.5,label="Original grid"),
             Line2D([],[],color="#43535c",marker="o",markerfacecolor="white",ls="--",lw=1.5,label="Finer grid")]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.064,.914),frameon=False,ncol=4)
    fig.text(.976,.862,"128-unit box  ·  right-hand pass at 0.20",ha="right",fontsize=9,color="#53616a")
    fig.text(.073,.053,"Shading shows the two sealed ranges.",fontsize=10,color="#53616a")
    fig.text(.545,.053,"Circles mark radius 15. Squares mark radius 25.",fontsize=10,color="#53616a")
    fig.savefig(args.output,facecolor="white",metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__=="__main__":main()
