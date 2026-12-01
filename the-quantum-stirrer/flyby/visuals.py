"""Render the flyby measurements and the primary run's measured field snapshots."""
import argparse
from pathlib import Path
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle

from batch import label
from measure import load, coordinates, original_branch, first_pass

PAPER="#faf8f3"
INK="#203039"
MUTED="#52646c"
TEAL="#18776e"
COPPER="#b34c20"
BLUE="#236b94"
ROSE="#ffabd1"
COLORS={.05:TEAL,.11:COPPER,.20:BLUE}


def setup():
    plt.rcParams.update({"font.family":"DejaVu Sans","figure.facecolor":PAPER,"axes.facecolor":PAPER,
                         "text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":"#98a6a7",
                         "xtick.color":MUTED,"ytick.color":MUTED,"axes.spines.top":False,
                         "axes.spines.right":False,"font.size":11})


def summary(root,out):
    setup()
    fig,axes=plt.subplots(1,2,figsize=(12.2,5.7),sharex=True,sharey=True)
    fig.subplots_adjust(top=.71,bottom=.21,left=.08,right=.965,wspace=.13)
    fig.text(.064,.919,"Six flybys past a moving vortex",size=23,weight="bold")
    fig.text(.066,.848,"Distance from the bar’s center to the original vortex. Each line starts 37 units away.",size=12,color=MUTED)
    for ax,b in zip(axes,(-8,8)):
        ax.axhspan(0,15,color="#ecefe5")
        ax.axhline(15,color="#99a792",lw=.9,ls=":")
        for speed,col in COLORS.items():
            a=load(root/(label(speed,b)+"-on.csv"))
            z,stop=original_branch(a,128)
            ax.plot(a["t"][:stop],abs(z[:stop]),color=col,lw=2,label=f"Speed {speed:.2f}")
        off=load(root/(label(.11,b)+"-off.csv"))
        z,stop=original_branch(off,128)
        ax.plot(off["t"][:stop],abs(z[:stop]),color="#59666c",ls=(0,(4,3)),lw=1.5)
        side="Left" if b<0 else "Right"
        ax.set_title(f"{side} of the vortex",loc="left",fontsize=15,weight="bold",pad=12)
        ax.set(xlim=(0,1400),ylim=(0,41),xlabel="Time after release",xticks=[0,350,700,1050,1400])
        ax.set_yticks([0,10,15,20,30,40])
    axes[0].set_ylabel("Bar-to-vortex distance")
    keys=[Line2D([],[],color=c,lw=2.6,label=f"Speed {v:.2f}") for v,c in COLORS.items()]
    keys.append(Line2D([],[],color="#59666c",ls="--",label="Coupling off at speed 0.11"))
    fig.legend(handles=keys,ncol=4,loc="lower center",bbox_to_anchor=(.5,.056),frameon=False,fontsize=10)
    fig.text(.5,.039,"First passage only. Shading marks the 15-unit limit set before release. Box side 128.",ha="center",size=9.5,color=MUTED)
    with out.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=150)
    plt.close(fig)


def film(root,frame_file,out):
    setup()
    a=load(root/"v11-right-on.csv")
    off=load(root/"v11-right-off.csv")
    c,v,_=coordinates(a)
    rel,stop=original_branch(off,128)
    with np.load(frame_file) as data:
        ts,rho,energy,x,y=[data[k] for k in ("t","rho","energy","x","y")]
    fig=plt.figure(figsize=(12,6.5),dpi=100)
    fig.text(.06,.918,"Can the vortex catch a passing bar?",fontsize=23,weight="bold")
    fig.text(.062,.855,"A rotating oscillon approaches from below at 0.11. The seeded vortex is already drifting.",fontsize=12,color=MUTED)
    clock=fig.text(.944,.922,"",ha="right",fontsize=16,weight="bold")
    gs=fig.add_gridspec(1,2,left=.066,right=.945,bottom=.175,top=.726,width_ratios=[1,1.24],wspace=.26)
    left=fig.add_subplot(gs[0,0]);right=fig.add_subplot(gs[0,1])
    dx=x[1]-x[0]
    extent=[x[0]-dx/2,x[-1]+dx/2,y[0]-dx/2,y[-1]+dx/2]
    im=left.imshow(rho[0],origin="lower",extent=extent,vmin=0,vmax=1.1,interpolation="nearest",cmap="viridis")
    left.set(xlim=(-29,29),ylim=(-59,12),xlabel="x position",ylabel="y position")
    left.set_title("Fluid density and bar",loc="left",fontsize=14,weight="bold",pad=10)
    contour=None
    cpath,=left.plot([],[],color="white",alpha=.82,lw=1.25)
    vpath,=left.plot([],[],color=ROSE,alpha=.85,lw=1.1)
    bar,=left.plot([],[],marker="+",ms=9,mew=1.7,color="white",ls="")
    core,=left.plot([],[],marker="D",ms=6,mec="#562d42",mew=.8,mfc=ROSE,ls="")
    right.axhspan(0,15,color="#eaf0e7");right.axhline(15,ls=":",lw=1,color="#869780")
    right.text(1370,15.8,"15-unit limit",size=9,ha="right",color=MUTED)
    coupled_line,=right.plot([],[],color=COPPER,lw=2.35,label="Coupled")
    off_line,=right.plot([],[],color="#536871",lw=1.8,ls=(0,(4,2)),label="Same launch, coupling off")
    dot,=right.plot([],[],marker="o",mfc=COPPER,mec=PAPER,ls="",ms=6)
    right.set(xlim=(0,1400),ylim=(0,45),xticks=[0,350,700,1050,1400],yticks=[0,10,20,30,40],
              xlabel="Time after release",ylabel="Center-to-core distance")
    right.set_title("How far apart are they?",loc="left",fontsize=14,weight="bold",pad=10)
    right.legend(loc="upper right",frameon=False,fontsize=10)
    fig.text(.06,.052,"White outlines the scalar energy. The white + follows its center. The pink diamond marks the vortex.",fontsize=10.5,color=MUTED)
    fig.canvas.draw()
    width,height=fig.canvas.get_width_height()
    cmd=["ffmpeg","-n","-nostdin","-v","error","-f","rawvideo","-pix_fmt","rgb24","-s",f"{width}x{height}",
         "-r","12","-i","-","-an","-c:v","libx264","-crf","19","-pix_fmt","yuv420p","-movflags","+faststart",str(out)]
    if out.exists():
        raise FileExistsError(out)
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
        for i,t in enumerate(ts):
            if contour is not None:
                contour.remove()
            im.set_data(rho[i])
            contour=left.contour(x,y,energy[i],levels=[.45*energy[i].max()],colors="white",linewidths=1.6)
            k=int(t)//2
            trail=slice(max(0,k-120),k+1)
            cpath.set_data(c.real[trail],c.imag[trail]);vpath.set_data(v.real[trail],v.imag[trail])
            bar.set_data([c[k].real],[c[k].imag]);core.set_data([v[k].real],[v[k].imag])
            coupled_line.set_data(a["t"][:k+1],abs(c[:k+1]-v[:k+1]))
            n=min(k+1,stop)
            off_line.set_data(off["t"][:n],abs(rel[:n]))
            dot.set_data([t],[abs(c[k]-v[k])])
            clock.set_text(f"T = {t:,}")
            fig.canvas.draw()
            rgb=np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3]).tobytes()
            proc.stdin.write(rgb)
        for _ in range(8):
            proc.stdin.write(rgb)
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError("Video encoder failed")
    plt.close(fig)


def orbit_views(root,out):
    setup()
    checks=root.parent/"checks"
    runs=[("Original grid",root/"v11-right-on.csv",.5,128),
          ("Finer grid",checks/"fine-v11-right-on.csv",.25,128),
          ("Wider box",checks/"wide-v11-right-on.csv",.5,256)]
    ramp=LinearSegmentedColormap.from_list("elapsed",["#dbb19a","#bd623a","#83371f","#462a39"])
    norm=Normalize(240,1400)
    fig,axes=plt.subplots(1,3,figsize=(13,5.65),sharex=True,sharey=True)
    fig.subplots_adjust(left=.073,right=.965,top=.70,bottom=.22,wspace=.20)
    fig.text(.060,.92,"Ride along with the moving vortex",size=23,weight="bold")
    fig.text(.062,.852,"Each trace follows the same incoming bar from first entry. The pink diamond stays at the moving fluid core.",size=12,color=MUTED)
    for ax,(name,path,dx,length) in zip(axes,runs):
        a=load(path)
        d=first_pass(a,dx,length)
        if d["final_time"]!=1400 or d["entry"] is None:
            raise ValueError(f"Incomplete primary encounter in {path}")
        bar,vortex,_=coordinates(a)
        use=(a["t"]>=d["entry"])&(a["t"]<=d["window_end"])
        z=(bar-vortex)[use]; ts=a["t"][use]
        points=np.column_stack((z.real,z.imag))
        line=LineCollection(np.stack((points[:-1],points[1:]),axis=1),cmap=ramp,norm=norm,linewidth=2.0)
        line.set_array(ts[:-1]);ax.add_collection(line)
        ax.add_patch(Circle((0,0),15,fill=False,ls=(0,(2,4)),lw=1,edgecolor="#96a499"))
        ax.axhline(0,color="#dce1dc",lw=.8,zorder=0);ax.axvline(0,color="#dce1dc",lw=.8,zorder=0)
        ax.scatter(0,0,marker="D",s=46,facecolor="#eeafd0",edgecolor="#60384c",zorder=6)
        ax.scatter(*points[0],s=47,facecolor=PAPER,edgecolor="#bb7450",lw=1.6,zorder=5)
        ax.scatter(*points[-1],s=40,facecolor="#462a39",edgecolor=PAPER,lw=.7,zorder=5)
        angle=np.sum(np.angle(z[1:]*z[:-1].conj()))/(2*np.pi)
        ax.set_title(name,loc="left",size=15,weight="bold",pad=24)
        ax.text(0,1.03,f"{abs(angle):.2f} net turns  ·  T = {int(ts[0])} to {int(ts[-1]):,}",
                transform=ax.transAxes,color=MUTED,size=10)
        ax.set(xlim=(-16,16),ylim=(-16,16),aspect="equal",xticks=[-15,0,15],yticks=[-15,0,15],
               xlabel="x from vortex")
    axes[0].set_ylabel("y from vortex")
    fig.text(.062,.067,"Open circle marks arrival. The line darkens with time. The dotted circle marks the 15-unit capture limit.",size=10.5,color=MUTED)
    with out.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--plot",type=Path)
    p.add_argument("--film",type=Path)
    p.add_argument("--orbits",type=Path)
    p.add_argument("--frames",type=Path)
    args=p.parse_args()
    if args.plot:
        summary(args.root,args.plot)
    if args.film:
        film(args.root,args.frames,args.film)
    if args.orbits:
        orbit_views(args.root,args.orbits)
