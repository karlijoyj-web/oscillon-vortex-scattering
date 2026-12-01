"""Draw the trajectories measured in the late-time checks."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from score import data, image, middle, pos

INK = "#1b2c3c"
WARM = "#b55727"
BLUE = "#25589d"
GREY = "#63717d"
VIOLET = "#764c93"
TEAL = "#087b72"
PAPER = "#fffefa"


def style(ax):
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bcc5c9")
    ax.grid(axis="y", color="#dfe4e4", linewidth=.7, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, color="#abb6bc", labelsize=10)


def read(root, name):
    return data(root / (name + ".csv"))


def mid1(root, output):
    fig = plt.figure(figsize=(12.8, 7.25), facecolor=PAPER)
    grid = fig.add_gridspec(2, 2, width_ratios=(1.8, 1), height_ratios=(2, 1),
                            left=.075, right=.97, top=.81, bottom=.11, hspace=.22, wspace=.19)
    distance = fig.add_subplot(grid[0, 0])
    spin = fig.add_subplot(grid[1, 0], sharex=distance)
    track = fig.add_subplot(grid[:, 1])
    fig.text(.075,.93,"The bar comes back on the finer grid",size=25,weight="bold",color=INK)
    fig.text(.075,.877,"T1D_mid1   /   Opposite-winding vortices in a 256-unit box   /   Solid tracks in native double precision",
             size=13,color=GREY)
    for ax in (distance, spin, track):
        style(ax)
        ax.set_facecolor(PAPER)
    distance.set_ylabel("Distance to second vortex")
    distance.tick_params(labelbottom=False)
    spin.set(xlabel="Simulation time", ylabel="Bar spin within r = 20")
    spin.axhline(0, color=GREY, lw=.8)
    distance.axvline(1400, ls=(0,(3,4)), color="#9fa9ad", lw=1)
    distance.text(1420,80,"original coarse cutoff",fontsize=9,color=GREY,va="center")
    track.set_title("Lab tracks after 1,400",pad=11,fontsize=13,weight="bold")
    track.set(xlabel="Lab x",ylabel="Lab y",ylim=(-55,48),xlim=(-53,-9),aspect="equal")
    for name, label, color in (("coarse-mid1","dx = 0.50",WARM),("native-mid1","dx = 0.25",BLUE)):
        a=read(root,name)
        t=a["t"]
        b=pos(a,"b0")
        v=pos(a,"c2")
        d=abs(b-v)
        distance.plot(t,d,color=color,lw=2.5,label=label)
        distance.scatter(t[-1],d[-1],s=33,color=color,zorder=4)
        distance.text(t[-1]+37,d[-1],f"{d[-1]:.1f}",color=color,fontsize=12,
                      weight="bold",va="center")
        spin.plot(t,a["b0_L20"],color=color,alpha=.92,lw=1.7)
        m=t>=1400
        for p,ls in ((b,"-"),(v,"--")):
            seg=p[m]
            track.plot(seg.real,seg.imag,ls=ls,color=color,lw=2.2 if ls=="-" else 1.35)
            track.scatter(seg[0].real,seg[0].imag,marker="o",s=38,fc=PAPER,ec=color,zorder=3)
            track.scatter(seg[-1].real,seg[-1].imag,marker="o" if ls=="-" else "x",
                          s=42,color=color,zorder=4)
        if name=="native-mid1":
            after=np.flatnonzero(t>=950)
            peak=after[np.argmax(d[after])]
            distance.annotate(f"{d[peak]:.1f} at {t[peak]:,.0f}",(t[peak],d[peak]),
                              xytext=(t[peak]+65,d[peak]+12),fontsize=10,color=BLUE,
                              arrowprops=dict(arrowstyle="-",color=BLUE,lw=.9))
    for name,color in (("equal-step-mid1",WARM),("half-fine-mid1",BLUE)):
        a=read(root,name)
        d=abs(pos(a,"b0")-pos(a,"c2"))
        distance.plot(a["t"],d,color=color,lw=1.35,ls=(0,(4,3)),alpha=.72,
                      label="Smaller time step" if name=="equal-step-mid1" else "_nolegend_")
        distance.text(a["t"][-1]+37,d[-1],f"{d[-1]:.1f}",color=color,fontsize=9,va="center")
    distance.legend(loc="upper left",frameon=False,ncol=3,fontsize=9)
    distance.set(xlim=(0,2580),ylim=(-1,105))
    track.legend(handles=[Line2D([],[],color=INK,label="Bar"),
                          Line2D([],[],color=INK,ls="--",label="Second vortex")],
                 loc="center left",bbox_to_anchor=(.01,.59),frameon=False,fontsize=9)
    fig.savefig(output/"double-flip-late.png",dpi=170,facecolor=PAPER)
    plt.close(fig)


def readers(root, output):
    fig, axs=plt.subplots(1,3,figsize=(14.1,5.65),facecolor=PAPER)
    fig.subplots_adjust(left=.065,right=.985,bottom=.17,top=.74,wspace=.21)
    fig.text(.065,.91,"The same reader in two box sizes",size=24,weight="bold",color=INK)
    fig.text(.065,.846,"Distance from Bar 2 to the moving +1 vortex. The reader starts clockwise on the same lane.",
             size=12.5,color=GREY)
    groups = [
        ("Original box  ·  L = 256",256,[("fine-cw","CW writer",TEAL),
                                         ("fine-ccw","CCW writer",VIOLET)]),
        ("Doubled box  ·  L = 512",512,[("wide-cw","CW writer",TEAL),
                                        ("wide-ccw","CCW writer",VIOLET)]),
        ("Reader alone  ·  L = 256",256,[("quiet-x-cw","Core x = −1.92",TEAL),
                                        ("quiet-x-ccw","Core x = −0.43",VIOLET)])]
    for ax,(title,length,series) in zip(axs,groups):
        style(ax)
        ax.set_facecolor(PAPER)
        ax.set_title(title,loc="left",pad=11,fontsize=13,weight="bold")
        ax.axhspan(0,15,facecolor="#e1e8e8",zorder=0)
        for name,label,color in series:
            a=read(root,name)
            b,c=middle(a)
            sep=abs(image(pos(a,b)-pos(a,c),length))
            ax.plot(a["t"],sep,color=color,lw=2.25,label=label)
            ax.scatter(a["t"][-1],sep[-1],s=25,color=color)
        ax.set(xlim=(0,3120),ylim=(-4,225),xticks=[0,1000,2000,3000],xlabel="Simulation time")
        ax.legend(loc="upper left",fontsize=10,frameon=False)
    axs[0].set_ylabel("Reader–vortex distance")
    fig.text(.065,.048,"Shading marks the 15-unit residence radius. For the doubled-box panel the partner vortex remains half a box away.",
             fontsize=10,color=GREY)
    fig.savefig(output/"reader-scattering.png",dpi=170,facecolor=PAPER)
    plt.close(fig)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs",type=Path,default=Path(__file__).resolve().parent/"runs")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--figure",choices=["mid1","reader","both"],default="both")
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.unicode_minus":True})
    if args.figure in ("mid1","both"):
        mid1(args.runs,args.out)
    if args.figure in ("reader","both"):
        readers(args.runs,args.out)
