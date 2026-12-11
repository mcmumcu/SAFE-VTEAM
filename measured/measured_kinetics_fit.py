"""Fit the VTEAM SET law and an exponential law to measured TaOx SET kinetics.

Data: bottger2020_fig4a_digitized.csv (same folder), digitized from
Boettger et al., Sci. Rep. 10, 16391 (2020), doi:10.1038/s41598-020-73254-2,
Fig. 4(a) (arXiv:2002.00700 vector PDF). Only the 'set_event' rows are fitted.

Prints the fit parameters and RMS residuals (decades) reported in the
article and writes fig_vteam_taox_set_fit.png (Supplementary Fig. S1).
"""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, FuncFormatter

HERE = Path(__file__).resolve().parent
rows = [r for r in csv.reader(open(HERE / "bottger2020_fig4a_digitized.csv")) if r and not r[0].startswith("#")]
ev = np.array([(float(v), float(t)) for c, v, t in rows[1:] if c == "set_event"])
V, lt = ev[:, 0], np.log10(ev[:, 1])


def vteam(q, v):
    """log10 t = log10 A - alpha*log10(v/V_on - 1)."""
    lA, Von, a = q
    return lA - a * np.log10(np.clip(v / Von - 1, 1e-12, None))


def expo(q, v):
    """log10 t = log10 t0 + kappa/(v - V0)/ln 10."""
    lt0, kap, V0 = q
    return lt0 + kap / (v - V0) / np.log(10)


def fit(model, q0, v, y, lb, ub):
    r = least_squares(lambda q: model(q, v) - y, q0, bounds=(lb, ub))
    return r.x, np.sqrt(np.mean(r.fun ** 2)), np.abs(r.fun).max()


fits = {}
for name, m in [("all", np.ones_like(V, bool)), ("t<=10us", lt <= -5)]:
    v, y = V[m], lt[m]
    qv, rv, mv = fit(vteam, [-8, 0.9 * v.min(), 4], v, y, [-30, 0.05, 0.1], [5, 0.999 * v.min(), 60])
    qe, re_, me = fit(expo, [-13, 11, 0.16], v, y, [-20, 0.1, -1], [-5, 50, 0.99 * v.min()])
    fits[name] = (qv, qe)
    print(f"{name}: n={m.sum()}  VTEAM A={10**qv[0]:.3e} s V_on={qv[1]:.4f} V alpha={qv[2]:.2f} "
          f"RMS {rv:.3f} dec (max {mv:.2f}) | exponential RMS {re_:.3f} dec (max {me:.2f})")
pub = [np.log10(1.19e-13), 11.2, 0.162]
print("published exponential on these events: RMS %.3f dec" % np.sqrt(np.mean((expo(pub, V) - lt) ** 2)))

# figure, one journal column
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "axes.titlelocation": "left"})
fig, ax = plt.subplots(figsize=(3.5, 2.7))
vg = np.linspace(0.40, 1.32, 400)
vw = np.linspace(V[lt <= -5].min() - 0.02, 1.32, 200)


def inside(v, y):
    k = (y > -9) & (y < 5)
    return v[k], 10 ** y[k]


ax.scatter(V, 10 ** lt, s=11, facecolor="#222222", edgecolor="none", zorder=3,
           label=f"measured SET events (n = {len(V)})")
ax.plot(*inside(vg, expo(fits["all"][1], vg)), color="#9a9a9a", lw=1.0, label="exponential law, RMS 1.19 dec")
ax.plot(*inside(vg, vteam(fits["all"][0], vg)), color="#1f4e9a", lw=1.6, label="VTEAM, RMS 1.24 dec")
ax.plot(*inside(vw, vteam(fits["t<=10us"][0], vw)), color="#7fa3d9", lw=1.4, ls="--",
        label="VTEAM, $t\\leq10\\,\\mu$s only")
ax.set_yscale("log")
ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
ax.yaxis.set_major_formatter(FuncFormatter(
    lambda y, _: f"$10^{{{int(round(np.log10(y)))}}}$" if int(round(np.log10(y))) % 3 == 0 else ""))
ax.set_xlim(0.40, 1.32)
ax.set_ylim(1e-9, 1e5)
ax.set_xlabel("|pulse amplitude| (V)")
ax.set_ylabel("SET time (s)")
ax.set_title("VTEAM law fits measured TaO$_x$ SET kinetics\nabout as well as an exponential law")
ax.legend(loc="upper right", handlelength=1.6)
fig.savefig(HERE / "fig_vteam_taox_set_fit.png")
