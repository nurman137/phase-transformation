"""Matplotlib figures (headless)."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .critical import critical_temperatures  # noqa: E402
from .transform import critical_times, predict  # noqa: E402

COLORS = {"martensite": "#c0392b", "bainite": "#e67e22",
          "ferrite": "#2e86c1", "pearlite": "#7d3c98"}
ORDER = ("martensite", "bainite", "ferrite", "pearlite")


def phase_vs_t85(composition, path, mark_t85=None, t_range=(1.0, 300.0)):
    """Stacked phase fractions of a fully austenitised point versus t8/5."""
    ts = np.logspace(np.log10(t_range[0]), np.log10(t_range[1]), 200)
    data = {k: [] for k in ORDER}
    for t in ts:
        r = predict(composition, float(t), None, peak_C=1350.0)
        for k in ORDER:
            data[k].append(100 * r.fractions[k])
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.stackplot(ts, *[data[k] for k in ORDER], labels=[k.capitalize() for k in ORDER],
                 colors=[COLORS[k] for k in ORDER], alpha=0.85)
    tM, tB = critical_times(composition)
    for t, lab in ((tM, "tM (100 % M)"), (tB, "tB (0 % M)")):
        if t_range[0] < t < t_range[1]:
            ax.axvline(t, color="k", ls=":", lw=1)
            ax.text(t, 3, " " + lab, ha="left", va="bottom", fontsize=8, rotation=90)
    if mark_t85:
        ax.axvline(mark_t85, color="k", lw=2)
        ax.text(mark_t85, 50, f" t8/5 = {mark_t85:.1f} s", rotation=90, va="center")
    ax.set_xscale("log")
    ax.set_xlim(*t_range)
    ax.set_ylim(0, 100)
    ax.set_xlabel("t8/5 (s)")
    ax.set_ylabel("Fraksi fasa (%)")
    ax.set_title(f"{composition.name}: fasa vs t8/5 (tahap 1, empiris, DEMO)", fontsize=10)
    ax.legend(loc="center right", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def cooling_curve(time_s, temp_C, composition, path):
    crit = critical_temperatures(composition)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    t = np.asarray(time_s)
    ax.plot(np.maximum(t - t[0], 1e-3), temp_C, "k-", lw=1.5, label="T(t)")
    ax.set_xscale("log")
    trans = ax.get_yaxis_transform()
    for name, val, col, va, x in (("Ac3", crit.Ac3, "#2e86c1", "bottom", 0.99),
                                  ("Ac1", crit.Ac1, "#5dade2", "bottom", 0.80),
                                  ("Bs", crit.Bs, "#e67e22", "top", 0.99),
                                  ("Ms", crit.Ms, "#c0392b", "top", 0.99)):
        ax.axhline(val, color=col, ls="--", lw=1)
        ax.text(x, val, f"{name} {val:.0f} °C", color=col, va=va, ha="right",
                fontsize=8, transform=trans)
    for lvl in (800, 500):
        ax.axhline(lvl, color="0.6", lw=0.8)
        ax.text(0.01, lvl, f"{lvl} °C", color="0.4", va="bottom", fontsize=7, transform=trans)
    ax.set_xlabel("Waktu sejak awal (s)")
    ax.set_ylabel("Suhu (°C)")
    ax.set_title("Siklus termal dan suhu kritis (Andrews / Steven-Haynes)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
