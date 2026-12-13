"""Reproduce the four numbered figures from the supplied tables and images."""

import os, tempfile, json
from pathlib import Path

cache = tempfile.TemporaryDirectory()
os.environ.update(MPLCONFIGDIR=cache.name, MPLBACKEND="Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates

D = Path("data")


def get(s):
    return json.loads((D / (s + ".json")).read_text())


def load(s):
    return np.genfromtxt(D / (s + ".csv"), delimiter=",", names=True)


ink = "#112F45"
teal = "#00776F"
rust = "#B6481E"
grey = "#516D80"
pale = "#E5EFF1"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": grey,
        "xtick.color": grey,
        "ytick.color": grey,
    }
)


def finish(fig, file):
    fig.savefig(
        file + ".png", dpi=210, facecolor="white", metadata={"Software": "Matplotlib"}
    )
    plt.close(fig)


a, b = get("imaging")[::5]
s = get("star")
fig, ax = plt.subplots(figsize=(10, 3.05))
fig.subplots_adjust(0, 0, 1, 1)
ax.set(xlim=(0, 10), ylim=(0, 3.05))
ax.axis("off")
for j, (name, key) in enumerate(
    zip(
        ["Draw", "Eligible", "Red", "Vetted", "Both < 3″", "Retained"],
        ["raw", "eligible", "stage1", "stage2", "localized", "retained"],
    )
):
    x = 2.05 + j * 1.41
    ax.text(x, 2.8, name, ha="center", va="center", weight="bold", color=grey)
    for i, row in enumerate(get("census")["draws"]):
        y = 2.25 - 0.62 * i
        c = [grey, grey, teal, rust][i]
        if not j:
            ax.text(
                0.07, y, row["label"], va="center", weight="bold", color=c, fontsize=13
            )
        if j:
            ax.plot([x - 1.41, x], [y, y], color=c, alpha=0.45, lw=1, zorder=0)
        v = row[key]
        ax.text(
            x,
            y,
            "—" if v is None else f"{v:,}",
            va="center",
            ha="center",
            fontsize=13,
            color=c,
            weight="bold",
            bbox=dict(boxstyle="round,pad=.29", fc="#F1F6F7", ec="none"),
        )
finish(fig, "fig1-census")
fig, axes = plt.subplots(2, 3, figsize=(10, 6.7))
fig.subplots_adjust(0.018, 0.045, 0.952, 0.94, wspace=0.055, hspace=0.19)
ra, dec = float(s["ra"]), float(s["dec"])
co = np.cos(np.deg2rad(dec))


def stamp(ax, key, r, label):
    z, h = fits.getdata(D / (key + ".fits"), header=True)
    y, x = np.mgrid[-r:r:400j, r:-r:400j]
    u, v = WCS(h).celestial.all_world2pix(
        ra + (x - 0.0055 * a["catwise"]["pm"][0]) / 3600 / co,
        dec + (y - 0.0055 * a["catwise"]["pm"][1]) / 3600,
        0,
    )
    q = map_coordinates(z.astype(float), [v, u], order=1, cval=np.nan)
    l, m, t = np.nanpercentile(q, [1, 50, 99.94])
    q = np.arcsinh((q - l) / max(m - l, 1e-6))
    ax.imshow(
        q,
        extent=(r, -r, -r, r),
        origin="lower",
        cmap="magma",
        vmin=0,
        vmax=np.nanpercentile(q, 99.94),
    )
    ax.set_title(label, fontsize=12, pad=7)
    ax.axis("off")
    for k in [-1, 1]:
        ax.plot([k * r * 0.12, k * r * 0.24], [0, 0], lw=1.35, color="#55F7F0")
        ax.plot([0, 0], [k * r * 0.12, k * r * 0.24], lw=1.35, color="#55F7F0")
    scale = 10 if r == 30 else 60
    ax.plot([0.87 * r, 0.87 * r - scale], [-0.82 * r] * 2, color="white", lw=2)
    ax.text(
        0.87 * r - scale / 2,
        -0.75 * r,
        str(scale) + "″",
        ha="center",
        color="white",
        fontsize=10,
    )
    if r == 30:
        ax.scatter(
            *a["priors"][0], s=70, facecolor="none", edgecolor="#57F7F4", linewidth=1.1
        )


for i, (key, title) in enumerate(
    zip(
        ["PSi", "W3", "W4"],
        ["Pan-STARRS i", "AllWISE W3   ·   12 μm", "AllWISE W4   ·   22 μm"],
    )
):
    stamp(axes[0, i], key, 30, title)
for i in [0, 1]:
    stamp(
        axes[1, i],
        "W" + str(3 + i),
        150,
        ["W3   ·   wider field", "W4   ·   wider field"][i],
    )
ax = axes[1, 2]
ax.set(xlim=(4, -4), ylim=(-4, 4), aspect=1)
ax.axvline(0, c=grey, lw=0.6)
ax.axhline(0, c=grey, lw=0.6)
ax.set_title("Fitted offsets   ·   arcsec", fontsize=12, pad=7)
ax.set_xticks([3, 0, -3], ["3 E", "0", "3 W"])
ax.set_yticks([3, 0, -3], ["3 N", "0", "3 S"])
ax.yaxis.tick_right()
for j, col in enumerate([teal, rust]):
    p = a["positions"][j]
    ax.add_patch(
        Circle(
            (0, 0),
            a["injections"]["W" + str(3 + j)]["radii"][2],
            fc="none",
            ec=col,
            ls="--",
        )
    )
    ax.scatter(*p, c=col, s=54)
    ax.annotate(
        "W" + str(3 + j),
        p,
        xytext=[(37, 29), (-19, -21)][j],
        textcoords="offset points",
        color=col,
        weight="bold",
    )
ax.scatter(0, 0, marker="+", color=ink, s=80)
finish(fig, "fig2-finder")
fig, axes = plt.subplots(
    1, 3, figsize=(10, 3.15), gridspec_kw={"width_ratios": [1, 1, 1.5]}
)
fig.subplots_adjust(0.07, 0.22, 0.985, 0.86, wspace=0.42)
q = load("spectrum")
for ax, x, name in zip(axes, [6564.61, 6709.65], ["Hα", "Li region"]):
    d = q["rest_A"] - x
    w = np.abs(d)
    sel = (w > 9) & (w < 22) & (q["ivar"] > 0)
    cont = np.polyval(np.polyfit(d[sel], q["flux"][sel], 1), d)
    ax.axvspan(-5, 5, color=pale)
    ax.axhline(1, lw=0.8, c=grey, ls=":")
    ax.plot(d, q["flux"] / cont, "o-", ms=3, c=teal)
    ax.set(
        xlim=(-22, 22),
        xticks=[-20, 0, 20],
        ylim=(0.59, 1.33),
        xlabel="Δ wavelength (Å)",
    )
    ax.set_title(name, pad=9)
axes[0].set_ylabel("Flux / local continuum")
ax = axes[2]
v = load("3061_visits")
t = (v["mjd"] - 57388) / 365.25
y = (v["dec"] - dec) * 3.6e6 - t * a["catwise"]["pm"][1]
X = np.array([t, np.ones(len(t)), (-1.0) ** np.arange(len(t))]).T
slope, c, p = np.linalg.lstsq(X, y, rcond=None)[0]
ax.axhline(0, c=grey, ls=":", lw=0.9)
ax.plot(t + 2016, y - c - X[:, 2] * p, "o", color=ink, ms=4)
ax.plot(t + 2016, t * slope, c=rust, lw=2)
ax.set(xlabel="Visit year", ylabel="North residual (mas)", xticks=[2015, 2019, 2023])
ax.set_title("NEOWISE minus Gaia", pad=9)
finish(fig, "fig3-spectrum-motion")
fig, axes = plt.subplots(1, 2, figsize=(10, 3.4))
fig.subplots_adjust(0.085, 0.2, 0.98, 0.87, wspace=0.19)
for ax, band in zip(axes, [3, 4]):
    for i, (obj, col, ls) in enumerate([(a, teal, "-"), (b, rust, "--")]):
        key = obj["gaia_dr3"][:4]
        q = load(key + "_W" + str(band))
        r = np.sort(
            np.where(
                (q["amp"] > 0)
                & (np.maximum(abs(q["dx_arcsec"]), abs(q["dy_arcsec"])) < 8.99),
                q["r"],
                np.inf,
            )
        )
        x = obj["neighbor_offset_arcsec"][band - 3]
        ax.step(
            np.r_[0, r, 50],
            np.r_[0, np.arange(1, 139) / 138, 1],
            where="post",
            c=col,
            ls=ls,
            lw=2,
            label=key,
        )
        ax.scatter(
            x,
            np.mean(r <= x),
            marker=["o", "s"][i],
            c=col,
            zorder=4,
            s=65,
            edgecolor="white",
        )
    ax.set(
        xlim=(0, 3.6 if band == 3 else 8.2),
        ylim=(-0.03, 1.05),
        xlabel="Recovered radius (arcsec)",
    )
    ax.axhline(0.95, c=grey, ls=":", lw=0.9)
    ax.set_title(f"W{band}   ·   isolated injections", pad=8)
    ax.legend(loc="lower right", frameon=False)
axes[0].set_ylabel("Cumulative fraction")
finish(fig, "fig4-recovery")
