"""Generate the one-page explainer graphic for the README.

Outputs docs/figures/explainer.svg and docs/figures/explainer.png.
Everything is drawn with matplotlib (no external images).

Run:  .venv\\Scripts\\python.exe -I src/make_explainer.py
"""
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch, FancyArrowPatch, Polygon

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"

# ---------------------------------------------------------------- palette
NAVY = "#1b2a49"
GREY = "#7a8599"
LIGHT = "#f3f5f9"
EDGE = "#dfe4ec"
LENS = "#c0392b"      # the lens (red dwarf)
SRC = "#e8871e"       # the source (red giant) and its light
EARTH = "#2e86de"
BLUE_BAND = "#3b6fd6"
RED_BAND = "#c4452f"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "svg.fonttype": "none",       # keep text as text in the SVG
    "axes.edgecolor": GREY,
    "axes.labelcolor": NAVY,
    "xtick.color": GREY,
    "ytick.color": GREY,
})

# ---------------------------------------------------------------- physics
U0 = 0.126          # impact parameter (Einstein units)
TE = 48.0           # Einstein time [days]
THETA_E = 0.65      # Einstein radius [mas]
G_BASE = 14.0


def magnification(u):
    return (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))


def centroid_shift(tau, u0=U0, theta_e=THETA_E):
    u2 = tau ** 2 + u0 ** 2
    return theta_e * tau / (u2 + 2), theta_e * u0 / (u2 + 2)


# coin analogy: 2.3 cm coin subtending 0.23 mas
PEAK_SHIFT = THETA_E * np.sqrt(2) / 4                      # mas, at u = sqrt(2)
COIN_KM = 0.023 / (PEAK_SHIFT * 1e-3 / 206265) / 1e3       # ~20,600 km

# ---------------------------------------------------------------- figure
fig = plt.figure(figsize=(16, 9), facecolor="white")
bg = fig.add_axes([0, 0, 1, 1])
bg.set_xlim(0, 1)
bg.set_ylim(0, 1)
bg.axis("off")


def T(x, y, s, size=13, color=NAVY, ax=bg, **kw):
    return ax.text(x, y, s, fontsize=size, color=color, **kw)


# title
T(0.5, 0.955, "A hidden red dwarf, weighed by its gravity", size=26,
  weight="bold", ha="center", va="center")
T(0.5, 0.912, "How a search through 2.75 billion Gaia light curves found a "
  "gravitational-microlensing event, and what it tells us",
  size=14, color=GREY, ha="center", va="center")

# panels
PX = [0.015, 0.262, 0.509, 0.756]
PW = 0.229
PY0, PY1 = 0.285, 0.875
TITLES = ["What happened", "Brightness", "Position", "Result"]
SUBS = ["gravitational lensing", "light curve", "astrometric shift",
        "lens mass"]
for i, x0 in enumerate(PX):
    bg.add_patch(FancyBboxPatch((x0, PY0), PW, PY1 - PY0,
                                boxstyle="round,pad=0,rounding_size=0.012",
                                fc=LIGHT, ec=EDGE, lw=1.2))
    bg.add_patch(Ellipse((x0 + 0.022, PY1 - 0.035), 0.029 * 9 / 16, 0.029,
                         fc=NAVY, ec="none", zorder=3))
    T(x0 + 0.022, PY1 - 0.035, str(i + 1), size=15, color="white",
      weight="bold", ha="center", va="center", zorder=4)
    T(x0 + 0.045, PY1 - 0.030, TITLES[i], size=18, weight="bold",
      va="center")
    T(x0 + 0.045, PY1 - 0.058, SUBS[i], size=11, color=GREY, va="center")

# ================================================================ panel 1
x0 = PX[0]
ax1 = fig.add_axes([x0 + 0.006, PY0 + 0.015, PW - 0.012, PY1 - PY0 - 0.12])
ax1.set_xlim(0, 10)
ax1.set_ylim(0, 10)
ax1.set_clip_on(False)
ax1.axis("off")
ax1.set_aspect("auto")

# axes is taller than wide in inches: correct circles for that
_bb = ax1.get_position()
ASP = (_bb.width * 16 / 10) / (_bb.height * 9 / 10)   # y-units per x-unit


def disc(ax, x, y, d, **kw):
    ax.add_patch(Ellipse((x, y), d, d * ASP, **kw))


YA = 5.9                         # optical axis height
XE, XL, XS = 0.9, 4.65, 8.9      # Earth, lens, source (lens ~ halfway)
H = 1.15                          # ray height at the lens plane

# straight (unbent) line of sight, dashed grey
ax1.plot([XE, XS], [YA, YA], color=GREY, lw=1, ls=(0, (3, 3)), alpha=0.7)
# light rays: thin-lens geometry, bent at the lens plane
for sgn, h in ((+1, H), (-1, 0.7 * H)):
    yb = YA + sgn * h
    xs = np.linspace(XE, XS, 300)
    y = np.where(xs < XL,
                 YA + (yb - YA) * (xs - XE) / (XL - XE),
                 YA + (yb - YA) * (XS - xs) / (XS - XL))
    k = np.exp(-((xs - XL) / 0.45) ** 2)
    y = y - sgn * 0.10 * k
    ax1.plot(xs, y, color=SRC, lw=2.2, alpha=0.95, solid_capstyle="round")
    for i_mid in (80, 230):        # arrow heads pointing toward Earth
        ax1.annotate("", xy=(xs[i_mid - 6], y[i_mid - 6]),
                     xytext=(xs[i_mid], y[i_mid]),
                     arrowprops=dict(arrowstyle="-|>", color=SRC, lw=0,
                                     mutation_scale=15))
# apparent direction of the upper image, extended back from Earth
slope = (H - 0.10) / (XL - XE)
ax1.plot([XL, XS], [YA + H - 0.10, YA + slope * (XS - XE)],
         color=SRC, lw=1.3, ls=(0, (2, 3)), alpha=0.6)
ax1.text(XS + 0.5, YA + slope * (XS - XE) + 0.2, "star appears here",
         fontsize=9.5, color=GREY, ha="right", va="bottom", linespacing=1.1)

# bodies
disc(ax1, XE, YA, 0.75, fc=EARTH, ec="none")
# tiny Gaia spacecraft: body + solar panels
gy = YA + 1.05
ax1.plot([XE - 0.35, XE + 0.35], [gy, gy], color=NAVY, lw=3,
         solid_capstyle="butt")
disc(ax1, XE, gy, 0.22, fc=NAVY, ec="none")
disc(ax1, XL, YA, 0.42, fc=LENS, ec="none")
disc(ax1, XS, YA, 1.05, fc=SRC, ec="none")

T(XE, YA - 0.75, "Earth\n+ Gaia", 12, ax=ax1, ha="center", va="top",
  weight="bold", linespacing=1.1)
T(XL, YA - 0.75, "faint red dwarf", 12, color=LENS, ax=ax1, ha="center",
  va="top", weight="bold")
T(XL, YA - 1.3, "the lens", 10.5, color=GREY, ax=ax1, ha="center", va="top")
T(XS, YA - 0.75, "red giant", 12, color=SRC, ax=ax1, ha="center", va="top",
  weight="bold")
T(XS, YA - 1.3, "the source", 10.5, color=GREY, ax=ax1, ha="center",
  va="top")

T(5.0, 9.45, "Gravity bends light (Einstein):\nthe lens acts like a magnifying glass",
  12, ax=ax1, ha="center", va="center", linespacing=1.3)

# distance brackets
def bracket(ax, xa, xb, y, label, color=GREY):
    ax.annotate("", xy=(xa, y), xytext=(xb, y),
                arrowprops=dict(arrowstyle="<->", color=color, lw=1.1,
                                shrinkA=0, shrinkB=0))
    ax.text((xa + xb) / 2, y - 0.28, label, fontsize=10.5, color=color,
            ha="center", va="top")


bracket(ax1, XE, XL, 3.85, "~5,000 light-years\n(1.5 kpc)")
bracket(ax1, XE, XS, 2.05, "~10,000 light-years (3.2 kpc)")

T(5.0, 0.55, "Aligned to within ~0.0001 arcsec\n2017 · lasted ~2 months",
  11.5, color=NAVY, ax=ax1, ha="center", va="center", weight="bold",
  linespacing=1.3)
T(10, 10.6, "not to scale", 9.5, color=GREY, ax=ax1, ha="right", va="top",
  style="italic")

# ================================================================ panel 2
x0 = PX[1]
ax2 = fig.add_axes([x0 + 0.045, PY0 + 0.125, PW - 0.062, PY1 - PY0 - 0.23])
# best-fit model with annual parallax (src/parallax_fit.py, Gaia G + ASAS-SN V), and the real data:
# ASAS-SN V (small grey, the shape of the curve) and Gaia BP / RP (the colour test), each as flux
# relative to its own quiet level (blending fs ~ 1, so this is the magnification)
import sys
import pandas as pd
sys.path.insert(0, str(ROOT / "src"))
import parallax_fit as pf  # noqa: E402
P_BEST = np.load(ROOT / "data" / "followup" / "parallax_best.npy")
T0_EV = P_BEST[0]
t = np.linspace(-165, 115, 1000)
A = pf.magnification(P_BEST, T0_EV + t, pf.sun_offset(T0_EV + t))
ax2.plot(t, A, color=SRC, lw=2.6, zorder=2)
_a = pd.read_csv(ROOT / "data" / "followup" / "asassn_1222334_red.csv", comment="#")
_a = _a[(_a.detected == 1) & ((_a.quality & 0x0613) == 0) & (_a.mag_err < 0.1) & (_a.band == "V")]  # V only (2017)
_ta = _a.bjd.values - T0_EV
_base = np.median(_a.mag.values[np.abs(_ta) > 150])
_w = (_ta > -160) & (_ta < 110)
ax2.plot(_ta[_w], 10 ** (-0.4 * (_a.mag.values[_w] - _base)), "o", ms=3.2, color="#9aa3b2", alpha=0.7,
         mec="none", zorder=2.5)
_g = pd.read_parquet(ROOT / "data" / "lc" / "170329679884731008.parquet")
for band, col, dx in (("bp", BLUE_BAND, -2.2), ("rp", RED_BAND, 2.2)):
    _t = _g[f"{band}_obs_time"].values + 2455197.5 - T0_EV
    _m = _g[f"{band}_mag"].values
    _b = np.nanmedian(_m[np.abs(_t) > 150])
    _w = (_t > -160) & (_t < 110) & np.isfinite(_m)
    # BP and RP are shifted 2.2 d apart so both stay visible (they are simultaneous)
    ax2.plot(_t[_w] + dx, 10 ** (-0.4 * (_m[_w] - _b)), "o", ms=8, color=col, mec="white", mew=0.9, zorder=4)
ax2.set_xlim(-160, 110)
ax2.set_ylim(0, 9.0)
ax2.set_yticks([1, 4, 8])
ax2.set_yticklabels(["1×", "4×", "8×"])
ax2.set_xticks([-150, -100, -50, 0, 50, 100])
ax2.tick_params(labelsize=10.5)
for s in ("top", "right"):
    ax2.spines[s].set_visible(False)
ax2.set_xlabel("days", fontsize=12)
ax2.set_ylabel("brightness", fontsize=12)
ax2.axhline(1, color=GREY, lw=0.8, ls=(0, (3, 3)), zorder=1)
ax2.text(108, 0.25, "normal: G = 14.0", fontsize=10.5, color=GREY, ha="right")
Amax = magnification(U0)
ax2.annotate(f"~{Amax:.0f}× brighter\n(2.2 mag)", xy=(4, Amax),
             xytext=(16, 7.0), fontsize=10.5, color=NAVY, va="center",
             arrowprops=dict(arrowstyle="-", color=GREY, lw=0.9))

# annotations below plot
ax2.text(-155, 8.7, "Earth's orbit makes\nit slightly lopsided\n→ a distance clue",
         fontsize=10.5, color=NAVY, va="top", linespacing=1.2)
ax2.text(-155, 6.9, "(parallax, πE)", fontsize=9.5, color=GREY, va="top")
yb = PY0 + 0.033
bg.plot([x0 + 0.020], [yb + 0.010], "o", ms=7, color=BLUE_BAND)
bg.plot([x0 + 0.020], [yb - 0.012], "o", ms=7, color=RED_BAND)
T(x0 + 0.033, yb, "Gaia blue & red light rise together\n→ not the star itself changing",
  11.5, va="center", linespacing=1.25)
ax2.plot([32], [5.3], "o", ms=4, color="#9aa3b2")
ax2.text(37, 5.3, "ASAS-SN\n(ground)", fontsize=9.5, color=GREY, va="center", linespacing=1.1)

# ================================================================ panel 3
# Four snapshots of the sky around the star, in units of the Einstein radius (to scale).
# The lens drifts past; the star's light is split into two images that are far too close to
# see separately; Gaia measures their combined light centre, which is pushed aside.
x0 = PX[2]
U0V = 0.35   # impact parameter used for the drawing (clearer than the real 0.126)
SNAPS = [(-2.0, "far apart"), (-0.9, "approaching"),
         (0.0, "closest"), (1.4, "moving away")]
# legend (two lines)
for j, row in enumerate([[("o", LENS, "lens (red dwarf)", 7, None), ("+", NAVY, "true star position", 9, None)],
                         [("o", SRC, "2 images of the star", 7, None), ("*", SRC, "light centre (Gaia)", 12, NAVY)]]):
    ly = PY1 - 0.083 - j * 0.022
    for i, (mk, col, lab, ms, mec) in enumerate(row):
        lx = x0 + 0.016 + i * 0.112
        bg.plot([lx], [ly], mk, ms=ms, color=col, mec=mec or col, mew=1.6 if mk == "+" else 0.8, alpha=0.9)
        bg.text(lx + 0.008, ly, lab, fontsize=10, color=NAVY, va="center")
T(x0 + PW / 2, PY1 - 0.142, "Gaia can't see the 2 images apart, only their\nlight centre ★, and that gets pushed aside",
  10.5, ha="center", va="center", linespacing=1.2)
CW, CH = PW / 2 - 0.010, 0.128
cells = [(x0 + 0.007, PY1 - 0.290), (x0 + PW / 2 + 0.003, PY1 - 0.290),
         (x0 + 0.007, PY1 - 0.430), (x0 + PW / 2 + 0.003, PY1 - 0.430)]
for k, ((tau, lab), (cx, cy)) in enumerate(zip(SNAPS, cells)):
    ax = fig.add_axes([cx, cy, CW, CH])
    xh = 3.0
    yh = xh * (CH * 9) / (CW * 16)
    ax.set_xlim(-xh, xh)
    ax.set_ylim(-yh - 0.25, yh - 0.25)
    ax.axis("off")
    bg.add_patch(FancyBboxPatch((cx, cy), CW, CH, boxstyle="round,pad=0,rounding_size=0.006",
                                fc="white", ec=EDGE, lw=0.8, zorder=0.5))
    Lx, Ly = tau, -U0V                       # lens relative to the source's true position
    vx, vy = -Lx, -Ly
    uu = np.hypot(vx, vy)
    ex, ey = vx / uu, vy / uu
    up, um = (uu + np.sqrt(uu**2 + 4)) / 2, (uu - np.sqrt(uu**2 + 4)) / 2
    Atot = magnification(uu)
    Ap, Am = (Atot + 1) / 2, (Atot - 1) / 2
    Px, Py = Lx + up * ex, Ly + up * ey
    Mx, My = Lx + um * ex, Ly + um * ey
    Cx, Cy = (Ap * Px + Am * Mx) / Atot, (Ap * Py + Am * My) / Atot
    ax.plot([-xh, xh], [Ly, Ly], color=LENS, lw=0.8, ls=(0, (1, 3)), alpha=0.5)   # lens track
    ax.annotate("", xy=(Lx + 0.75, Ly), xytext=(Lx + 0.2, Ly),
                arrowprops=dict(arrowstyle="-|>", color=LENS, lw=1.0, mutation_scale=9, alpha=0.7))
    ax.add_patch(Ellipse((Lx, Ly), 2, 2, fc="none", ec=LENS, lw=1, ls=(0, (3, 2)), alpha=0.5, clip_on=False))
    ax.plot(Lx, Ly, "o", ms=7, color=LENS, zorder=3)
    for X, Y, Ai in ((Px, Py, Ap), (Mx, My, Am)):
        ax.plot(X, Y, "o", ms=3 + 4.0 * np.sqrt(Ai), color=SRC, alpha=0.6, mec="none", zorder=2)
    ax.plot(0, 0, "+", ms=10, mew=1.8, color=NAVY, zorder=4)
    ax.plot(Cx, Cy, "*", ms=12, color=SRC, mec=NAVY, mew=0.9, zorder=5)
    T(cx + 0.004, cy + CH - 0.006, f"{k + 1}  {lab}", 9.5, color=NAVY, ha="left", va="top", zorder=6)
    T(cx + CW - 0.004, cy + 0.006, f"{Atot:.1f}× brighter" if Atot > 1.05 else "normal brightness",
      8.5, color=GREY, ha="right", va="bottom", zorder=6)

T(x0 + PW / 2, PY0 + 0.108,
  "Dashed circle: Einstein ring, θE = 0.65 mas.\n"
  "Its size sets the mass. Max shift 0.23 mas\n"
  f"= a 1-euro coin seen from ~{COIN_KM / 1e3:.0f},000 km",
  11, ha="center", va="center", linespacing=1.25)
T(x0 + PW / 2, PY0 + 0.035,
  "Detected at 6.6σ; checked against\n3,489 neighbouring stars",
  11.5, ha="center", va="center", linespacing=1.25, weight="bold")

# ================================================================ panel 4
x0 = PX[3]
cx = x0 + PW / 2
bg.add_patch(Ellipse((cx, 0.735), 0.06 * 9 / 16, 0.06, fc=LENS, ec="none"))
bg.add_patch(Ellipse((cx, 0.735), 0.088 * 9 / 16, 0.088, fc="none", ec=LENS,
                     lw=1.0, alpha=0.35, ls=(0, (2, 2))))
T(cx, 0.655, "0.14 ± 0.02", 30, color=LENS, ha="center", va="center",
  weight="bold")
T(cx, 0.613, "Sun masses", 15, ha="center", va="center")
T(cx, 0.567, "1.5 kpc (~5,000 light-years) away", 12.5, ha="center",
  va="center")
T(cx, 0.533, "a faint red dwarf, invisible itself", 12.5, ha="center",
  va="center", style="italic")

bg.plot([x0 + 0.02, x0 + PW - 0.02], [0.512, 0.512], color=EDGE, lw=1.2)
T(cx, 0.490, "Mass from two measurements:", 11.5, ha="center", va="center",
  weight="bold")
T(cx, 0.462, "ring size θE (position, panel 3)", 11, ha="center",
  va="center")
T(cx, 0.437, "parallax πE (brightness, panel 2)", 11, ha="center",
  va="center")
T(cx, 0.403, r"$M = \theta_\mathrm{E}\,/\,(8.14\ \pi_\mathrm{E})$", 14,
  ha="center", va="center")
T(cx, 0.373, "θE in mas, M in Sun masses", 9.5, color=GREY, ha="center",
  va="center")

bg.add_patch(FancyBboxPatch((x0 + 0.010, PY0 + 0.012), PW - 0.020, 0.052,
                            boxstyle="round,pad=0,rounding_size=0.008",
                            fc="white", ec=LENS, lw=1.2))
T(cx, PY0 + 0.038, "Not in Gaia's DR4 lensing catalogue\n"
  "(1,360 events): found by our search", 10.5, ha="center", va="center", linespacing=1.25,
  color=NAVY)

# ================================================================ bottom strip
SY0, SY1 = 0.075, 0.245
bg.add_patch(FancyBboxPatch((0.015, SY0), 0.97, SY1 - SY0,
                            boxstyle="round,pad=0,rounding_size=0.012",
                            fc="white", ec=EDGE, lw=1.2))
T(0.030, SY1 - 0.028, "The search", 16, weight="bold", va="center")
T(0.118, SY1 - 0.028, "how the candidate was found", 11, color=GREY,
  va="center")

steps = [
    ("2.75 billion Gaia\nlight curves", "7 TB, Gaia DR4"),
    ("Stream 1.4 TB", "only what is needed"),
    ("GPU: fit a lensing model\nto every brightening star", "point-lens (PSPL) fit"),
    ("Filter artefacts\n& known events", "cross-match catalogues"),
    ("Human + AI review", "light curve, astrometry, checks"),
]
n = len(steps)
bx0, bx1 = 0.03, 0.97
gap = 0.028
bw = (bx1 - bx0 - gap * (n - 1)) / n
by0, bh = SY0 + 0.022, 0.092
for k, (main, sub) in enumerate(steps):
    xb = bx0 + k * (bw + gap)
    hi = k == n - 1
    bg.add_patch(FancyBboxPatch((xb, by0), bw, bh,
                                boxstyle="round,pad=0,rounding_size=0.01",
                                fc=LIGHT if not hi else "#fbeeec",
                                ec=EDGE if not hi else LENS, lw=1.2))
    T(xb + bw / 2, by0 + bh * 0.60, main, 12.5, ha="center", va="center",
      weight="bold", linespacing=1.2)
    T(xb + bw / 2, by0 + bh * 0.17, sub, 10, color=GREY, ha="center",
      va="center")
    if k < n - 1:
        bg.add_patch(FancyArrowPatch((xb + bw + 0.004, by0 + bh / 2),
                                     (xb + bw + gap - 0.004, by0 + bh / 2),
                                     arrowstyle="-|>", mutation_scale=16,
                                     color=NAVY, lw=1.5))

# footer
T(0.5, 0.035, "Data: Gaia DR4 (ESA/Gaia/DPAC) · ASAS-SN   ·   "
  "Analysis: M. Kühne with Claude (AI)   ·   "
  "Candidate event, not peer-reviewed", 10.5, color=GREY, ha="center",
  va="center")

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "explainer.svg", facecolor="white")
fig.savefig(OUT / "explainer.png", dpi=200, facecolor="white")
print("wrote", OUT / "explainer.svg", OUT / "explainer.png")
print(f"peak shift {PEAK_SHIFT:.3f} mas, coin distance {COIN_KM:,.0f} km, "
      f"A_max {magnification(U0):.2f}")
