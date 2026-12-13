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
t = np.linspace(-165, 115, 1000)
u = np.sqrt(U0 ** 2 + (t / TE) ** 2)
A = magnification(u)
ax2.plot(t, A, color=SRC, lw=2.6, zorder=2)
rng = np.random.default_rng(3)
for band, col, off in (("blue", BLUE_BAND, -3.0), ("red", RED_BAND, 3.0)):
    tt = np.sort(rng.uniform(-150, 100, 30)) + off
    uu = np.sqrt(U0 ** 2 + (tt / TE) ** 2)
    ax2.plot(tt, magnification(uu) * (1 + rng.normal(0, 0.025, tt.size)),
             "o", ms=5, color=col, mec="white", mew=0.6, zorder=3)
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
T(x0 + 0.033, yb, "Same in every colour → it is not\nthe star itself changing",
  11.5, va="center", linespacing=1.25)

# ================================================================ panel 3
x0 = PX[2]
ax3 = fig.add_axes([x0 + 0.010, PY0 + 0.155, PW - 0.020, PY1 - PY0 - 0.26])
tau = np.linspace(-10, 10, 2000)
dx, dy = centroid_shift(tau)
ax3.plot(dx, dy, color=SRC, lw=2.6, zorder=2)
# time direction arrows
for tv in (-3.0, 3.0):
    i = np.searchsorted(tau, tv)
    ax3.annotate("", xy=(dx[i + 8], dy[i + 8]), xytext=(dx[i], dy[i]),
                 arrowprops=dict(arrowstyle="-|>", color=SRC, lw=0,
                                 mutation_scale=15))
# true position
ax3.plot(0, 0, "+", ms=13, mew=2, color=NAVY, zorder=3)
ax3.text(0, -0.032, "true position", fontsize=10.5, color=NAVY,
         ha="center", va="top")
# peak shift
tp = np.sqrt(2 - U0 ** 2)
px, py = centroid_shift(np.array([tp]))
ax3.plot(px, py, "o", ms=8, color=SRC, mec=NAVY, mew=1.2, zorder=4)
ax3.annotate("", xy=(px[0], py[0]), xytext=(0, 0),
             arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.3,
                             mutation_scale=12, shrinkA=4, shrinkB=5))
ax3.text(px[0] + 0.01, py[0] + 0.03,
         f"max shift\n{PEAK_SHIFT:.2f} mas", fontsize=11, color=NAVY,
         ha="right", va="bottom", linespacing=1.15)
ax3.text(-0.15, 0.085, "apparent path\nof the star", fontsize=10.5, color=SRC,
         ha="center", va="bottom", weight="bold", linespacing=1.15)
ax3.set_xlim(-0.275, 0.275)
ax3.set_ylim(-0.10, 0.19)
ax3.set_aspect("equal")
ax3.axis("off")
# scale bar 0.1 mas
ax3.plot([0.15, 0.25], [-0.075, -0.075], color=NAVY, lw=2)
ax3.text(0.20, -0.083, "0.1 mas", fontsize=10, color=NAVY, ha="center",
         va="top")

T(x0 + PW / 2, PY1 - 0.115, "While lensed, the star's image is\n"
  "also pulled slightly sideways", 12, ha="center", va="center",
  linespacing=1.3)
T(x0 + PW / 2, PY0 + 0.108,
  "Gaia saw the star's position move by\n"
  "0.23 thousandths of an arcsec (mas):\n"
  f"a 1-euro coin seen from ~{COIN_KM / 1e3:.0f},000 km",
  11.5, ha="center", va="center", linespacing=1.25)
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
