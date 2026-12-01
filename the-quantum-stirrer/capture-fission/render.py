"""Draw the measured fine-grid scalar-energy fields in the frame of the positive vortex."""
import argparse
from pathlib import Path
from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation, colors
import numpy as np

from score import read

HERE = Path(__file__).resolve().parent
BG = "#101821"
TEXT = "#f4efdf"
MUTED = "#b5c4c8"
ACCENT = "#73e2cf"
GOLD = "#ffca74"
COLORMAP = colors.LinearSegmentedColormap.from_list("scalar_energy", [
    (0, "#111b29"), (.10, "#20304c"), (.23, "#4a395f"), (.42, "#a15350"),
    (.64, "#ed914e"), (.82, "#ffd080"), (1, "#fff6c8")], N=256)
NORM = colors.PowerNorm(.57, vmin=0, vmax=.58, clip=True)
plt.rcParams.update({"font.family":"DejaVu Sans", "text.color":TEXT, "axes.labelcolor":MUTED,
                     "xtick.color":MUTED, "ytick.color":MUTED, "figure.facecolor":BG,
                     "axes.facecolor":BG, "savefig.facecolor":BG})


def load(runs, name):
    with np.load(runs / name / "frames.npz") as source:
        a = read(runs / name / "trace.csv")
        if not np.array_equal(a["t"], source["t"]):
            raise ValueError("Trace and frames have different clocks")
        return SimpleNamespace(trace=a, length=int(source["length"]),
                               energy=source["energy"], scale=int(source["scale"]))


def view(t):
    # A fixed track and framing rule for both panels. Zoom out as the escaping piece travels.
    span = max(82., 75. + .068 * max(t - 380, 0))
    x = 2. - .058 * max(t - 340, 0)
    y = -6. + 8. * min(t / 300, 1.)
    return x-span/2, x+span/2, y-span/2, y+span/2


def field_panel(ax, data, index, limits):
    row = data.trace[index]
    L = data.length
    extent = [-L/2-row["vx"], L/2-row["vx"], -L/2-row["vy"], L/2-row["vy"]]
    artist = ax.imshow(data.energy[index].astype(float) / data.scale, cmap=COLORMAP, norm=NORM,
                       origin="lower", interpolation="bilinear", extent=extent)
    ax.plot(0, 0, marker="+", color=ACCENT, markersize=8, markeredgewidth=1.3)
    ax.set(xlim=limits[:2], ylim=limits[2:], xticks=[], yticks=[], aspect="equal",
           facecolor=COLORMAP(0))
    for spine in ax.spines.values():
        spine.set(color="#344355", linewidth=.7)
    return artist


def trajectory(ax, pair):
    cw, ccw = (item.trace for item in pair)
    two = cw["n"] == 2
    near = np.minimum(cw["d1_vortex"], cw["d2_vortex"])
    far = np.maximum(cw["d1_vortex"], cw["d2_vortex"])
    ax.plot(cw["t"][~two], cw["d1_vortex"][~two], color=GOLD, lw=1.7)
    ax.plot(cw["t"][two], far[two], color=GOLD, lw=2.1, label="CW · departing daughter")
    ax.plot(cw["t"][two], near[two], color=ACCENT, lw=1.8, label="CW · daughter at core")
    ax.plot(ccw["t"], ccw["d1_vortex"], color="#c4a7e7", ls="--", lw=1.6, label="CCW · intact bar")
    ax.set(xlim=(0, cw["t"][-1]), ylim=(0, max(far[two])*1.07),
           xlabel="Time", ylabel="Distance to vortex")
    ax.grid(axis="y", color="#31404e", alpha=.8, lw=.6)
    ax.spines[["top","right"]].set_visible(False)
    for key in ("bottom","left"):
        ax.spines[key].set_color("#5a6975")


def still(pair, target):
    fig = plt.figure(figsize=(14.4, 8.45), dpi=128)
    fig.text(.04, .952, "A vortex splits a clockwise bar and keeps one daughter",
             fontsize=23, weight="semibold", va="center")
    fig.text(.04, .905, "Same lane and speed in both rows. The green cross follows the +1 vortex. "
             "Each column shows the same physical scale in both runs.", fontsize=11, color=MUTED)
    times = [0, 350, 400, 1000]
    grid = fig.add_gridspec(2, 4, left=.128, right=.978, bottom=.20, top=.84,
                            wspace=.035, hspace=.085)
    for j, t in enumerate(times):
        for i, data in enumerate(pair):
            ax = fig.add_subplot(grid[i, j])
            idx = int(np.flatnonzero(data.trace["t"] == t)[0])
            x0, x1, y0, y1 = limits = view(t)
            field_panel(ax, data, idx, limits)
            if i == 0:
                ax.set_title(f"T = {t:,}", fontsize=13, loc="left", pad=7)
            if j == 0:
                label = "Clockwise" if i == 0 else "Counter-\nclockwise"
                ax.text(-.075, .5, label, va="center", ha="right", fontsize=12,
                        transform=ax.transAxes, weight="semibold", linespacing=1.2)
            if i == 1:
                sx, sy = x0+(x1-x0)*.08, y0+(y1-y0)*.08
                ax.plot([sx, sx+10], [sy, sy], color=TEXT, lw=1.5)
    fig.text(.13, .134, "Scalar energy density", fontsize=10, color=MUTED)
    cb = fig.add_axes([.245, .131, .18, .014])
    cbar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=NORM,cmap=COLORMAP), cax=cb,
                        orientation="horizontal", ticks=[0,.1,.3,.58])
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(labelsize=8)
    fig.text(.505, .136, "White scale bars = 10 units", fontsize=10, color=MUTED)
    fig.text(.13, .062, "Periodic box 256 × 256    ·    1,024 × 1,024 grid    ·    "
             "Speed 0.28    ·    Impact parameter +10    ·    Native double precision",
             fontsize=10, color=MUTED)
    fig.savefig(target, metadata={"Software":"Matplotlib"})
    plt.close(fig)


def film(pair, target):
    fig = plt.figure(figsize=(12, 8), dpi=100)
    fig.text(.064, .949, "Same flyby. Opposite incoming spin.", fontsize=22, weight="semibold")
    clock = fig.text(.944, .952, "", fontsize=14, ha="right", color=ACCENT)
    fig.text(.064, .904, "Scalar energy in the frame of the moving +1 vortex, marked in green",
             fontsize=10, color=MUTED)
    grid = fig.add_gridspec(1, 2, left=.055, right=.95, bottom=.367, top=.838, wspace=.055)
    axes, pictures = [], []
    for i, (data, label) in enumerate(zip(pair, ["Clockwise input", "Counterclockwise input"])):
        ax = fig.add_subplot(grid[0, i])
        pictures.append(field_panel(ax, data, 0, view(0)))
        ax.set_title(label, fontsize=12, loc="left")
        axes.append(ax)
    plot = fig.add_axes([.114, .106, .798, .166])
    trajectory(plot, pair)
    plot.legend(loc="lower center", bbox_to_anchor=(.5,1.0), ncol=3, frameon=False,
                fontsize=8.5, labelcolor=MUTED, handlelength=2)
    marker = plot.axvline(0, color=TEXT, lw=1.2, alpha=.9)
    w = animation.FFMpegWriter(fps=10, codec="libx264", bitrate=2400,
                               extra_args=["-pix_fmt","yuv420p","-threads","1","-movflags","+faststart"])
    with w.saving(fig, str(target), fig.dpi):
        for idx, t in enumerate(pair[0].trace["t"]):
            clock.set_text(f"T = {t:,.0f}")
            marker.set_xdata([t,t])
            for picture, ax, data in zip(pictures, axes, pair):
                r = data.trace[idx]
                L = data.length
                picture.set_data(data.energy[idx].astype(float) / data.scale)
                picture.set_extent([-L/2-r["vx"], L/2-r["vx"], -L/2-r["vy"], L/2-r["vy"]])
                limits = view(t)
                ax.set(xlim=limits[:2], ylim=limits[2:])
            w.grab_frame()
        for _ in range(9):
            w.grab_frame()
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--runs", type=Path, default=HERE / "runs")
    parser.add_argument("--still-only", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    pair = [load(args.runs, case) for case in ("fine-cw", "fine-ccw")]
    still(pair, args.out / "two-spins.png")
    if not args.still_only:
        film(pair, args.out / "one-vortex-two-spins.mp4")
