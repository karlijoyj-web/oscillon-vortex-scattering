"""Make the four-field film from stored energy pixels and measured intrinsic spin."""
import argparse
import json
from pathlib import Path
import subprocess

import matplotlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from table_score import track, score
from experiment import HERE

PAPER=(238,238,220)
MUTED=(158,175,187)
GOLD=np.array([255,188,91])
TEAL=np.array([91,226,204])
PINK=(255,117,168)
BACK=(12,19,31)
PANEL=(22,32,46)
FIELD=(12,20,32)
RULE=(60,77,92)
FONT=Path(matplotlib.get_data_path())/"fonts/ttf"
W,H=1280,760
CASES=("cw-plus","cw-minus","ccw-plus","ccw-minus")


def face(size,bold=False,mono=False):
    name="DejaVuSansMono" if mono else "DejaVuSans"
    return ImageFont.truetype(str(FONT/(name+("-Bold" if bold else "")+".ttf")),size)


BIG=face(34,True); HEAD=face(24,True); TEXT=face(16); LABEL=face(14); NUMBER=face(29,True,True)
SMALL=face(13); TICK=face(12,mono=True); CLOCK=face(20,True,True)


def txt(draw,x,y,text,font=TEXT,color=PAPER,anchor=None):
    draw.text((x,y),text,font=font,fill=color,anchor=anchor)


def diamond(draw,x,y,r=6):
    draw.polygon([(x,y-r),(x+r,y),(x,y+r),(x-r,y)],fill=PINK,outline=BACK,width=1)


def to_color(j):
    return tuple(map(int,TEAL if j>=0 else GOLD))


class Flyby:
    def __init__(self,folder,case,off_path=None):
        self.case=case
        self.a=track(folder/(case+".csv"))
        self.s=score(folder/(case+".csv"),off_path)
        with np.load(folder/(case+"-frames.npz"),allow_pickle=False) as pic:
            self.t,self.en,self.bounds=(pic[k] for k in ("t","energy","bounds"))
        self.last=min(int(self.t[-1]),self.s["valid_to"])
        if self.s["out"]["30"]:
            self.last=min(self.last,int(5*np.ceil(self.s["out"]["30"]["t"]/5)))
        self.slots=np.flatnonzero(self.t<=self.last)
        self.last=int(self.t[self.slots[-1]])
        self.cut25=self.s["out"]["25"]
        self.cut30=self.s["out"]["30"]

    def card(self,canvas,x,y,at):
        d=ImageDraw.Draw(canvas)
        d.rounded_rectangle((x,y,x+602,y+274),radius=12,fill=PANEL,outline=RULE)
        rot="CW" if self.case.startswith("cw-") else "CCW"
        q="+1" if "plus" in self.case else "−1"
        txt(d,x+14,y+10,f"{rot} bar   ×   {q} vortex",HEAD)
        t=min(at,self.last)
        i=int(np.searchsorted(self.t,t,side="right")-1);t=int(self.t[i])
        a=self.a; row=a[t]; j=row["J28"]; col=to_color(j)
        side=207; left,top=x+16,y+51
        scale=np.minimum(1,(np.maximum(self.en[i],0)/.43)**.68)
        ink=np.array(FIELD)+scale[:,:,None]*(np.asarray(col)-np.asarray(FIELD))
        im=Image.fromarray(np.uint8(np.clip(ink[::-1],0,255))).resize((side,side),Image.Resampling.BILINEAR)
        canvas.paste(im,(left,top))
        d.rectangle((left,top,left+side,top+side),outline=RULE)
        xmin,xmax,ymin,ymax=self.bounds[i]
        def xy(z):
            return left+(z.real-xmin)/(xmax-xmin)*side, top+(ymax-z.imag)/(ymax-ymin)*side
        c=complex(row["vx"],row["vy"])
        diamond(d,*xy(c),6)
        bx,by=xy(row["x"]+1j*row["y"])
        # A short faint segment makes the center-to-core distance legible.
        hx,hy=xy(c)
        for p in np.arange(.12,.94,.13):
            d.line((bx+(hx-bx)*p,by+(hy-by)*p,bx+(hx-bx)*(p+.045),by+(hy-by)*(p+.045)),fill=(143,156,166),width=1)
        sx,sy=x+246,y+49
        txt(d,sx,sy,"Intrinsic spin",LABEL,MUTED)
        txt(d,sx,sy+19,f"{j:+.2f}",NUMBER,col)
        txt(d,x+579,sy+25,"CCW" if j>=0 else "CW",TEXT,col,"ra")
        txt(d,sx,sy+65,f"Distance   {row['r']:.1f}",TEXT)
        # A common vertical spin scale and common clock serve all panels.
        gx,gy,gw,gh=sx,sy+103,329,58
        tmax=max(1400,at)
        def chart(tt,jj):return gx+gw*tt/tmax, gy+gh/2-gh*jj/68
        d.line((gx,gy+gh/2,gx+gw,gy+gh/2),fill=RULE,width=1)
        txt(d,gx-4,gy+gh/2,"0",TICK,MUTED,"rm")
        sample=list(range(0,t+1,4))
        if not sample or sample[-1]!=t:sample.append(t)
        for past,now in zip(sample,sample[1:]):
            d.line([chart(past,a["J28"][past]),chart(now,a["J28"][now])],fill=to_color(a["J28"][now]),width=2)
        cx,cy=chart(t,j);d.ellipse((cx-3,cy-3,cx+3,cy+3),fill=col)
        txt(d,sx,sy+169,"T = 0",TICK,MUTED)
        txt(d,x+578,sy+169,f"{tmax:,}",TICK,MUTED,"ra")
        if at>self.last: state=f"Held at T = {t} after reaching 30"
        elif len(self.s["visits"])>1 and self.s["visits"][1]["qualification"] is not None and t>=self.s["visits"][1]["qualification"]:
            state="Captured on the second visit"
        elif self.s["next_entry"] and t>=self.s["next_entry"]:state="Returned inside 10"
        elif self.s["next_entry"] and t>=self.s["apex_t"]:state="Turned back short of 25"
        elif self.cut25 and t>=self.cut25["t"]:state="Outbound past 25"
        elif self.s["exit"] is not None and t>=self.s["exit"]:state="Outside 15"
        elif self.s["entry"] is not None and t>=self.s["entry"]:state="Inside the first encounter"
        else:state="Approaching"
        txt(d,sx,sy+194,state,LABEL,PAPER)


def compose(shots,t):
    img=Image.new("RGB",(W,H),BACK);d=ImageDraw.Draw(img)
    txt(d,30,19,"Fast-bar spin table",BIG)
    txt(d,30,67,"Right-hand launches   ·   speed 0.20   ·   original 128-unit box and grid",TEXT,MUTED)
    txt(d,1246,27,f"T = {t:,}",CLOCK,PAPER,"ra")
    for shot,(x,y) in zip(shots,[(30,111),(648,111),(30,402),(648,402)]):
        shot.card(img,x,y,t)
    d=ImageDraw.Draw(img)
    txt(d,31,700,"Scalar energy",LABEL,MUTED)
    d.ellipse((153,702,166,715),fill=tuple(GOLD));txt(d,175,699,"CW spin",LABEL)
    d.ellipse((258,702,271,715),fill=tuple(TEAL));txt(d,281,699,"CCW spin",LABEL)
    diamond(d,390,709);txt(d,405,699,"Original vortex",LABEL)
    txt(d,1246,699,"Each camera follows the pair without rotating",LABEL,MUTED,"ra")
    return img


def end_card(scores):
    img=Image.new("RGB",(W,H),BACK);d=ImageDraw.Draw(img)
    txt(d,74,54,"Which spin made it out to 25?",face(42,True))
    txt(d,75,117,"First outward crossing   ·   positive spin is counterclockwise",TEXT,MUTED)
    positions=(88,430,616,849,1035)
    txt(d,positions[0],211,"Incoming bar   ×   vortex",face(19,True))
    txt(d,positions[1],171,"128-unit box",face(20,True))
    txt(d,positions[3],171,"256-unit box",face(20,True))
    for n,x in enumerate(positions[1:]):txt(d,x,213,"Original grid" if n%2==0 else "Fine grid",TEXT,MUTED)
    for i,case in enumerate(("cw-plus","ccw-plus","cw-minus","ccw-minus")):
        top=254+76*i
        d.line((76,top,1206,top),fill=RULE)
        name=("CW" if case.startswith("cw-") else "CCW")+"   ×   "+("+1" if "plus" in case else "−1")
        txt(d,positions[0],top+19,name,HEAD)
        for x,mesh in zip(positions[1:],("base","fine","wide","widefine")):
            e=scores[mesh][case]["out"]["25"]
            if e:
                j=e["J28"];txt(d,x,top+17,f"{j:+.2f}",NUMBER,to_color(j))
            else:txt(d,x,top+21,"Unreached",TEXT,MUTED)
    txt(d,77,576,"Which +1 launch came back and qualified for capture?",face(22,True))
    def capture(mesh,case):
        t=next((v["qualification"] for v in scores[mesh][case]["visits"] if v["qualification"] is not None),None)
        return f"T = {t:,}" if t is not None else "unreached"
    for y,width,spin,coarse,fine,case in [(625,128,"CCW","return_base","fine","ccw-plus"),
                                          (661,256,"CW","return_wide","widefine","cw-plus")]:
        txt(d,78,y,f"{width} box   ·   {spin} bar",face(17,True))
        txt(d,365,y,f"Original grid   {capture(coarse,case)}",TEXT)
        txt(d,718,y,f"Fine grid   {capture(fine,case)}",TEXT)
    txt(d,77,713,"The wide CCW / +1 tracks reached 25 before the distant partner ended the clean measurement.",LABEL,MUTED)
    return img


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs",type=Path,default=HERE/"runs/base")
    ap.add_argument("--extension",type=Path,default=HERE/"return-run/base")
    ap.add_argument("--scores",type=Path,default=HERE/"scores.json")
    ap.add_argument("--film",type=Path,default=HERE/"truth-table.mp4")
    ap.add_argument("--poster",type=Path,default=HERE/"truth-table.png")
    args=ap.parse_args()
    shots=[Flyby(args.extension if c=="ccw-plus" else args.runs,c,args.runs/(c+"-off.csv")) for c in CASES]
    compose(shots,320).save(args.poster)
    card=end_card(json.loads(args.scores.read_text())).tobytes()
    cmd=["ffmpeg","-hide_banner","-loglevel","error","-n","-f","rawvideo","-pix_fmt","rgb24","-s",f"{W}x{H}",
         "-r","20","-i","pipe:0","-an","-c:v","libx264","-threads","2","-preset","medium","-crf","18",
         "-pix_fmt","yuv420p","-movflags","+faststart",str(args.film)]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
        for t in np.r_[np.zeros(9,dtype=int),np.arange(0,1401,5),np.arange(1415,3201,15),np.full(25,3200)]:
            proc.stdin.write(compose(shots,int(t)).tobytes())
        for _ in range(66):proc.stdin.write(card)
        proc.stdin.close()
        if proc.wait()!=0:raise RuntimeError("movie encoder failed")


if __name__=="__main__":main()
