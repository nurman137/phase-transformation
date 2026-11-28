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
PRODUCT_ORDER = ("ferrite", "pearlite", "bainite", "martensite")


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


def ttt_diagram(model, path, grain_size=8.0):
    """Isothermal start (1 %) and finish (99 %) lines of the Li model."""
    T = np.linspace(model.Ms + 1, model.Ae3 - 1, 400)
    lines = model.ttt(grain_size, T)
    fig, ax = plt.subplots(figsize=(8, 5))
    for name in ("ferrite", "pearlite", "bainite"):
        ts, tf = lines[name]
        ok = np.isfinite(ts)
        ax.plot(ts[ok], T[ok], color=COLORS[name], lw=2, label=f"{name.capitalize()} mulai (1 %)")
        ax.plot(tf[ok], T[ok], color=COLORS[name], lw=1.2, ls="--", label=f"{name.capitalize()} selesai (99 %)")
    _critical_lines(ax, model)
    ax.set_xscale("log")
    ax.set_xlim(1e-2, 1e5)
    ax.set_ylim(model.Ms - 60, model.Ae3 + 40)
    ax.set_xlabel("Waktu isotermal (s)")
    ax.set_ylabel("Suhu (°C)")
    ax.set_title(f"TTT model Li (1998), {model.composition.name}, ASTM G = {grain_size:g} (DEMO)", fontsize=10)
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _critical_lines(ax, model):
    trans = ax.get_yaxis_transform()
    for name, val, col, va in (("Ae3", model.Ae3, "#2e86c1", "bottom"), ("Ae1", model.Ae1, "#5dade2", "top"),
                               ("Bs", model.Bs, "#e67e22", "bottom"), ("Ms", model.Ms, "#c0392b", "bottom")):
        ax.axhline(val, color=col, ls=":", lw=1)
        ax.text(0.005, val, f"{name} {val:.0f} °C", color=col, va=va, fontsize=8, transform=trans)


def cct_diagram(model, curves, path, peak_C=1350.0, mark_t85=None):
    """Welding CCT: cooling curves, start lines per product, final % and HV."""
    fig, ax = plt.subplots(figsize=(9, 6))
    for c in curves:
        lw = 2.2 if mark_t85 and abs(c["t85_s"] - mark_t85) < 1e-9 else 0.8
        ax.plot(np.maximum(c["time_s"], 1e-3), c["temp_C"], color="0.35", lw=lw)
    for name in PRODUCT_ORDER:
        pts = [(c["starts"][name][0], c["starts"][name][1]) for c in curves
               if name in c["starts"] and c["fractions"][name] >= 0.01]
        if pts:
            x, y = zip(*pts)
            ax.plot(np.maximum(x, 1e-3), y, "o-", color=COLORS[name], ms=4, lw=1.6,
                    label=f"{name.capitalize()} mulai")
    for i, c in enumerate(curves):
        f = c["fractions"]
        txt = "\n".join(f"{k[0].upper()}{100*f[k]:.0f}" for k in PRODUCT_ORDER if f[k] >= 0.005)
        x_end = np.interp(150.0, c["temp_C"][::-1], np.maximum(c["time_s"], 1e-3)[::-1])
        y_txt = 150 if i % 2 == 0 else 60
        ax.text(x_end, y_txt, f"{txt}\n{c['hv']:.0f}HV\n({c['t85_s']:g} s)", fontsize=6.5,
                ha="center", va="top" if i % 2 == 0 else "top", color="k")
    _critical_lines(ax, model)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4)
    ax.set_ylim(-160, model.Ae3 + 50)
    ax.set_xlabel("Waktu sejak melewati Ae3 saat pendinginan (s)")
    ax.set_ylabel("Suhu (°C)")
    ax.set_title(f"CCT las (model Li 1998), {model.composition.name}, Tpeak {peak_C:.0f} °C; "
                 f"angka bawah = % fasa, HV, (t8/5)", fontsize=9)
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def phase_vs_t85_kinetic(composition, curves, path, mark_t85=None, peak_C=1350.0, shape="2D"):
    """Stacked final fractions of the kinetic model versus t8/5."""
    ts = np.array([c["t85_s"] for c in curves])
    keys = ORDER + ("austenite",)
    data = {k: np.array([100 * c["fractions"][k] for c in curves]) for k in keys}
    cols = dict(COLORS, austenite="#bdc3c7")
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.stackplot(ts, *[data[k] for k in keys], labels=[k.capitalize() for k in keys],
                 colors=[cols[k] for k in keys], alpha=0.85)
    ax2 = ax.twinx()
    ax2.plot(ts, [c["hv"] for c in curves], "k-", lw=1.5)
    ax2.set_ylabel("Kekerasan Maynier (HV)")
    if mark_t85:
        ax.axvline(mark_t85, color="k", lw=2)
        ax.text(mark_t85, 50, f" t8/5 = {mark_t85:.1f} s", rotation=90, va="center")
    ax.set_xscale("log")
    ax.set_xlim(ts[0], ts[-1])
    ax.set_ylim(0, 100)
    ax.set_xlabel("t8/5 (s)")
    ax.set_ylabel("Fraksi fasa (%)")
    ax.set_title(f"{composition.name}: fasa vs t8/5, model kinetik Li (siklus {shape}, "
                 f"Tpeak {peak_C:.0f} °C, DEMO)", fontsize=9)
    ax.legend(loc="center right", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
