"""Stage-2 kinetic model: austenite decomposition along any T(t) path.

Rate law (general form as documented for COMSOL Metal Processing, with the
Li-Niebuhr-Meekisho-Atteridge choices a = 0.4, Cr = 0):

    dX/dt = fG fC fT |Tu - T|^m  X^(a(1-X)) (1-X)^(aX)

             ferrite              pearlite                   bainite
    fG       2^(0.41 G)           2^(0.32 G)                 2^(0.29 G)
    1/fC     exp(1+6.31C+1.78Mn   exp(-4.25+4.12C+4.36Mn     exp(-10.23+10.18C+0.85Mn
             +0.31Si+1.12Ni       +0.44Si+1.71Ni+3.33Cr      +0.55Ni+0.90Cr+0.36Mo)
             +2.70Cr+4.06Mo)      +5.19 sqrt(Mo))
    fT       exp(-27.5 kcal/RT)   exp(-27.5 kcal/RT)         exp(-27.5 kcal/RT)
    Tu, m    Ae3, 3               Ae1, 3                     Bs, 2

M. V. Li, D. V. Niebuhr, L. L. Meekisho, D. G. Atteridge, Metall. Mater.
Trans. B 29 (1998) 661-672. G is the ASTM austenite grain size number, T in
kelvin, time in seconds.

Martensite: Koistinen-Marburger (1959), f = 1 - exp(-0.011 (Ms - T)).

Implementation choices (DEMO, documented in the README):
* Ae1/Ae3 = Andrews Ac1/Ac3, Ms = Andrews.
* Bs (upper limit of bainite): default ``bs_model="kirkaldy"``,
  Bs = 656 - 58C - 35Mn - 75Si - 15Ni - 34Cr - 41Mo (Kirkaldy & Venugopalan
  1983 as commonly quoted; NOT checked against the original paper), or
  ``"steven_haynes"`` (as in stage 1). The choice changes the bainite /
  martensite balance strongly; see README.
* Incubation by the Scheil additivity rule up to X = 1 %, then the rate law.
* Ferrite: T < Ae3, X = F / F_max, F capped by a linear para-equilibrium
  limit between Ae3 and Ae1. Pearlite: T < Ae1. Bainite: Ms < T < Bs.
  Reactions run concurrently down to Ms and compete for the austenite left.
  Pearlite is capped by the carbon balance 0.0218 F + 0.77 P <= C (DEMO).
  Pearlite and bainite X are measured against the austenite still available.
* No reaction while heating. Heating above Ac1 converts products back to
  austenite linearly between Ac1 and Ac3.
* Austenite grain size from the peak temperature of the current austenite
  cycle via a DEMO lookup table (no grain-growth kinetics).

Tempering indicators (no hardness change is applied):
* Hollomon-Jaffe parameter P = T (C + log10 t), T in K, t in h, C = 18
  (Grange & Baughman: C = 18 adequate for carbon and alloy steels),
  accumulated over the whole history after martensite has formed by the
  equivalent-time additivity rule (Nehrenberg), for 100 C <= T < Ac1.
* Tempering peak: highest temperature reached on a later reheat while
  martensite is present and the cell stays below Ac1.
"""
from dataclasses import asdict, dataclass, field, replace
from math import sqrt

import numpy as np

from .critical import critical_temperatures
from .transform import DH36_SOLIDUS_C, zone_of

R_KCAL = 1.98720425864083e-3   # kcal/(mol K)
Q_KCAL = 27.5
A_LI = 0.4
X_START = 0.01
X_FINISH = 0.99
KM_ALPHA = 0.011
HJ_C = 18.0
HJ_T_MIN_C = 100.0
EUTECTOID_C = 0.77
FERRITE_C = 0.0218
PRODUCTS = ("ferrite", "pearlite", "bainite", "martensite")

# DEMO: ASTM grain size versus peak temperature of the austenite cycle.
DEFAULT_GRAIN_TABLE = ((1400.0, 3.0), (1300.0, 4.0), (1200.0, 5.0),
                       (1100.0, 7.0), (1000.0, 8.0), (-1e9, 10.0))


def grain_size_from_peak(peak_C, table=DEFAULT_GRAIN_TABLE):
    peak = np.asarray(peak_C, dtype=float)
    out = np.full(peak.shape, table[-1][1])
    for limit, G in reversed(table):
        out = np.where(peak >= limit, G, out)
    return out


def g_li(X):
    X = np.clip(X, 1e-12, 1 - 1e-12)
    return X ** (A_LI * (1 - X)) * (1 - X) ** (A_LI * X)


def s_integral(X, n=20001):
    """S(X) = int_0^X dx / g(x), via x = u^(5/3) to remove the x^-0.4 singularity."""
    p = 1 / (1 - A_LI)
    u = np.linspace(0.0, X ** (1 - A_LI), n)[1:]
    x = u ** p
    f = p * u ** (p - 1) / g_li(x)
    f = np.concatenate(([p], f))           # limit of integrand at u -> 0
    u = np.concatenate(([0.0], u))
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(u)))


S_START = s_integral(X_START)
S_FINISH = s_integral(X_FINISH)


def bs_kirkaldy(c):
    """Bainite start, Kirkaldy & Venugopalan (1983) as commonly quoted (unverified)."""
    return 656 - 58 * c.C - 35 * c.Mn - 75 * c.Si - 15 * c.Ni - 34 * c.Cr - 41 * c.Mo


class LiModel:
    def __init__(self, composition, grain_table=DEFAULT_GRAIN_TABLE, bs_model="kirkaldy"):
        c = composition
        self.composition = c
        crit = critical_temperatures(c)
        if isinstance(bs_model, (int, float)) and not isinstance(bs_model, bool):
            crit = replace(crit, Bs=float(bs_model))
        elif bs_model == "kirkaldy":
            crit = replace(crit, Bs=bs_kirkaldy(c))
        elif bs_model != "steven_haynes":
            raise ValueError("bs_model must be 'kirkaldy', 'steven_haynes' or a temperature in C")
        self.bs_model = bs_model
        self.crit = crit
        self.Ae1, self.Ae3, self.Bs, self.Ms = crit.Ac1, crit.Ac3, crit.Bs, crit.Ms
        self.grain_table = grain_table
        self.lnFC_F = 1 + 6.31 * c.C + 1.78 * c.Mn + 0.31 * c.Si + 1.12 * c.Ni + 2.70 * c.Cr + 4.06 * c.Mo
        self.lnFC_P = (-4.25 + 4.12 * c.C + 4.36 * c.Mn + 0.44 * c.Si + 1.71 * c.Ni
                       + 3.33 * c.Cr + 5.19 * sqrt(c.Mo))
        self.lnFC_B = -10.23 + 10.18 * c.C + 0.85 * c.Mn + 0.55 * c.Ni + 0.90 * c.Cr + 0.36 * c.Mo
        self.F_max = float(np.clip((EUTECTOID_C - c.C) / (EUTECTOID_C - FERRITE_C), 0, 1))
        if self.Bs <= self.Ms:
            raise ValueError("Bs <= Ms for this composition; outside model range")

    def grain_size(self, peak_C):
        return grain_size_from_peak(peak_C, self.grain_table)

    def rates(self, T_C, G):
        """Rate constants K (1/s) of ferrite, pearlite and bainite at T."""
        T_C = np.asarray(T_C, dtype=float)
        G = np.broadcast_to(np.asarray(G, dtype=float), T_C.shape)
        fT = np.exp(-Q_KCAL / (R_KCAL * (T_C + 273.15)))
        dF = np.clip(self.Ae3 - T_C, 0, None)
        dP = np.clip(self.Ae1 - T_C, 0, None)
        dB = np.clip(self.Bs - T_C, 0, None)
        above_ms = T_C > self.Ms
        kF = np.where(above_ms, 2 ** (0.41 * G) * np.exp(-self.lnFC_F) * fT * dF ** 3, 0.0)
        kP = np.where(above_ms, 2 ** (0.32 * G) * np.exp(-self.lnFC_P) * fT * dP ** 3, 0.0)
        kB = np.where(T_C > self.Ms, 2 ** (0.29 * G) * np.exp(-self.lnFC_B) * fT * dB ** 2, 0.0)
        return kF, kP, kB

    def ttt(self, G, T_C):
        """Isothermal start (1 %) and finish (99 %) times in s; inf where inactive."""
        kF, kP, kB = self.rates(T_C, G)
        out = {}
        for name, k in (("ferrite", kF), ("pearlite", kP), ("bainite", kB)):
            with np.errstate(divide="ignore"):
                out[name] = (np.where(k > 0, S_START / k, np.inf),
                             np.where(k > 0, S_FINISH / k, np.inf))
        return out

    def base_fractions(self):
        return {"ferrite": self.F_max, "pearlite": 1 - self.F_max,
                "bainite": 0.0, "martensite": 0.0}


class KineticTracker:
    """Vectorised phase state per cell, advanced with every temperature frame."""

    MAX_DT_K = 2.0       # temperature change per sub-step
    MAX_DX = 0.02        # transformed fraction per sub-step

    def __init__(self, model: LiModel, shape, initial=None):
        self.m = model
        self.shape = tuple(shape) if np.ndim(shape) else (int(shape),)
        init = initial or model.base_fractions()
        z = lambda v=0.0: np.full(self.shape, float(v))  # noqa: E731
        self.F, self.P = z(init["ferrite"]), z(init["pearlite"])
        self.B, self.M = z(init["bainite"]), z(init["martensite"])
        self.S = {k: z() for k in ("ferrite", "pearlite", "bainite")}
        self.peak_aus = z(-np.inf)
        self.peak = z(-np.inf)
        self.A_ms, self.M_base, self.Tmin = z(np.nan), z(), z(np.inf)
        self.start_T = {k: z(np.nan) for k in PRODUCTS}
        self.start_t = {k: z(np.nan) for k in PRODUCTS}
        self.hj_P = z(np.nan)            # Hollomon-Jaffe parameter of present martensite
        self.temper_peak = z(np.nan)     # highest reheat temperature below Ac1
        self._Tmin_M = z(np.inf)
        self.t, self.T = None, None

    @property
    def A(self):
        return np.clip(1 - self.F - self.P - self.B - self.M, 0, 1)

    def update(self, time_s, temp_C):
        T1 = np.asarray(temp_C, dtype=float)
        if T1.shape != self.shape:
            raise ValueError(f"field shape {T1.shape} != tracker shape {self.shape}")
        t1 = float(time_s)
        if self.t is None:
            self.t, self.T = t1, T1.copy()
            np.maximum(self.peak, T1, out=self.peak)
            self._austenitise(T1)
            return
        if t1 <= self.t:
            raise ValueError("time must increase between updates")
        t0, T0 = self.t, self.T
        cooling = T1 <= T0
        lo, hi = self.m.Ms, self.m.Ae3
        # Only cooling cells holding austenite inside the diffusional range
        # [Ms, Ae3] need fine sub-steps; martensite is closed-form in Tmin and
        # austenitisation depends on temperature only.
        seg = cooling & (self.A > 1e-12) & (np.minimum(T0, T1) < hi) & (np.maximum(T0, T1) > lo)
        idx = np.flatnonzero(seg)
        if idx.size:
            dTe = np.abs(np.clip(T0[idx], lo, hi) - np.clip(T1[idx], lo, hi))
            dT_lim = self.MAX_DT_K / max(float(dTe.max()), 1e-30)
            G_seg = self.m.grain_size(self.peak_aus[idx])
        tau = 0.0                               # fraction of the frame done
        while tau < 1.0 - 1e-12:
            h = 1.0 - tau
            if idx.size:
                Ta = T0[idx] + tau * (T1[idx] - T0[idx])
                kmax = float(np.max(np.maximum.reduce(self.m.rates(Ta, G_seg))))
                lim = dT_lim
                if kmax > 0:
                    lim = min(lim, self.MAX_DX / (kmax * (t1 - t0)))
                h = min(h, max(lim, 1e-7))
            Tm = T0 + (tau + 0.5 * h) * (T1 - T0)
            tm = t0 + (tau + 0.5 * h) * (t1 - t0)
            self._substep(Tm, h * (t1 - t0), tm, cooling=cooling)
            tau += h
        self.t, self.T = t1, T1.copy()
        self._austenitise(T1)                   # do not miss a peak at the frame end
        np.maximum(self.peak, T1, out=self.peak)

    # ------------------------------------------------------------------
    def _austenitise(self, T):
        m = self.m
        target = np.clip((T - m.Ae1) / (m.Ae3 - m.Ae1), 0, 1)
        A = self.A
        grow = target > A + 1e-12
        if not np.any(grow):
            np.maximum(self.peak_aus, np.where(A > 0, T, -np.inf), out=self.peak_aus)
            return
        fresh = grow & (A < 1e-9)
        self.peak_aus = np.where(fresh, T, self.peak_aus)
        rest = np.where(grow, (1 - target) / np.maximum(1 - A, 1e-30), 1.0)
        for name in ("F", "P", "B", "M"):
            setattr(self, name, getattr(self, name) * rest)
        np.maximum(self.peak_aus, np.where(self.A > 0, T, -np.inf), out=self.peak_aus)
        full = grow & (target >= 1)
        for k in PRODUCTS:
            self.start_T[k][full] = np.nan
            self.start_t[k][full] = np.nan

    def _temper(self, T, dt):
        m = self.m
        has_m = self.M > 1e-6
        gone = ~has_m
        self.hj_P[gone] = np.nan
        self.temper_peak[gone] = np.nan
        self._Tmin_M[gone] = np.inf
        if not np.any(has_m):
            return
        self._Tmin_M = np.where(has_m, np.minimum(self._Tmin_M, T), self._Tmin_M)
        reheat = has_m & (T > self._Tmin_M + 5.0) & (T < m.Ae1)
        self.temper_peak = np.where(reheat, np.fmax(self.temper_peak, T), self.temper_peak)
        act = has_m & (T >= HJ_T_MIN_C) & (T < m.Ae1)
        if np.any(act):
            TK = T[act] + 273.15
            P0 = self.hj_P[act]
            with np.errstate(over="ignore"):
                teq = np.where(np.isfinite(P0), 10.0 ** (np.nan_to_num(P0) / TK - HJ_C), 0.0)
            self.hj_P[act] = TK * (HJ_C + np.log10(teq + dt / 3600.0))

    def _substep(self, T, dt, t, cooling):
        m = self.m
        self._austenitise(T)
        self._temper(T, dt)
        self.S["ferrite"][T >= m.Ae3] = 0.0
        self.S["pearlite"][T >= m.Ae1] = 0.0
        self.S["bainite"][T >= m.Bs] = 0.0
        above_ms = T >= m.Ms
        self.A_ms[above_ms] = np.nan
        self.Tmin[above_ms] = np.inf
        if not np.any(cooling):
            return
        A = self.A
        live = cooling & (A > 1e-12)
        if not np.any(live):
            return
        G = m.grain_size(self.peak_aus)
        kF, kP, kB = m.rates(T, G)
        F_cap = m.F_max * np.clip((m.Ae3 - T) / (m.Ae3 - m.Ae1), 0, 1)
        norms = {"ferrite": np.full(self.shape, m.F_max),
                 "pearlite": self.P + A, "bainite": self.B + A}
        current = {"ferrite": self.F, "pearlite": self.P, "bainite": self.B}
        incs = {}
        for name, k in (("ferrite", kF), ("pearlite", kP), ("bainite", kB)):
            norm = norms[name]
            X = np.where(norm > 0, current[name] / np.maximum(norm, 1e-30), 0.0)
            on = live & (k > 0)
            started = X >= X_START
            self.S[name] = np.where(on & ~started, self.S[name] + k * dt / S_START, self.S[name])
            nucleate = on & ~started & (self.S[name] >= 1.0)
            grow = on & started
            inc = np.where(grow, norm * k * g_li(X) * dt, 0.0)
            inc = np.where(nucleate, norm * X_START - current[name], inc)
            newly = nucleate & np.isnan(self.start_T[name])
            self.start_T[name][newly] = T[newly]
            self.start_t[name][newly] = t
            incs[name] = np.clip(inc, 0, None)
        incs["ferrite"] = np.minimum(incs["ferrite"], np.clip(F_cap - self.F, 0, None))
        F_carbon = (m.composition.C - EUTECTOID_C * self.P) / FERRITE_C
        incs["ferrite"] = np.minimum(incs["ferrite"], np.clip(F_carbon - self.F, 0, None))
        # carbon mass balance: 0.0218 F + 0.77 P <= C (pearlite cannot hold more
        # carbon than the steel has; bainite/martensite carbon ignored)
        P_cap = (m.composition.C - FERRITE_C * (self.F + incs["ferrite"])) / EUTECTOID_C
        incs["pearlite"] = np.minimum(incs["pearlite"], np.clip(P_cap - self.P, 0, None))
        total = incs["ferrite"] + incs["pearlite"] + incs["bainite"]
        scale = np.where(total > A, A / np.maximum(total, 1e-30), 1.0)
        self.F = self.F + incs["ferrite"] * scale
        self.P = self.P + incs["pearlite"] * scale
        self.B = self.B + incs["bainite"] * scale
        # martensite (athermal), on the austenite present when Ms is crossed
        below = live & ~above_ms
        first = below & np.isnan(self.A_ms)
        self.A_ms[first] = self.A[first]
        self.M_base[first] = self.M[first]
        newly = first & np.isnan(self.start_T["martensite"]) & (self.A_ms > 1e-6)
        self.start_T["martensite"][newly] = T[newly]
        self.start_t["martensite"][newly] = t
        self.Tmin = np.where(below, np.minimum(self.Tmin, T), self.Tmin)
        fM = np.where(below, self.M_base + self.A_ms * (1 - np.exp(-KM_ALPHA * (m.Ms - self.Tmin))),
                      self.M)
        self.M = np.where(below, np.maximum(self.M, fM), self.M)

    def fractions(self):
        return {"ferrite": self.F.copy(), "pearlite": self.P.copy(), "bainite": self.B.copy(),
                "martensite": self.M.copy(), "austenite": self.A.copy()}


@dataclass(frozen=True)
class KineticResult:
    zone: str
    peak_C: float
    grain_size_ASTM: float
    t85_s: float | None
    rate700_K_s: float | None
    fractions: dict
    start_C: dict
    hv_maynier: float | None
    critical: dict
    warnings: list = field(default_factory=list)
    tempering_P: float | None = None
    temper_peak_C: float | None = None

    def to_dict(self):
        return asdict(self)

    def percent(self):
        return {k: round(100 * v, 1) for k, v in self.fractions.items()}


def simulate_cycle(composition, time_s, temp_C, solidus_C=DH36_SOLIDUS_C,
                   grain_table=DEFAULT_GRAIN_TABLE, model=None, bs_model="kirkaldy"):
    """Run the kinetic model on one thermal cycle."""
    from .cooling import summarize_cycle
    from .hardness import hv_maynier, maynier_range_warnings

    m = model or LiModel(composition, grain_table, bs_model)
    t = np.asarray(time_s, dtype=float)
    T = np.asarray(temp_C, dtype=float)
    cs = summarize_cycle(t, T)
    tr = KineticTracker(m, (1,))
    for ti, Ti in zip(t, T):
        tr.update(ti, np.array([Ti]))
    fr = {k: float(v[0]) for k, v in tr.fractions().items()}
    starts = {k: (float(v[0]) if np.isfinite(v[0]) else None) for k, v in tr.start_T.items()}
    warnings = ["Li (1998) kinetics with DEMO grain-size table and Andrews Ae1/Ae3"]
    if m.bs_model == "kirkaldy":
        warnings.append("Bs from Kirkaldy-Venugopalan form quoted from secondary memory (unverified)")
    elif not isinstance(m.bs_model, str):
        warnings.append(f"Bs set explicitly to {m.Bs:.0f} C")
    zone = zone_of(cs.peak_C, m.crit, solidus_C)
    if zone == "FZ":
        warnings.append("FZ: base-metal composition used; filler dilution not modelled")
    hv = None
    if cs.rate700_K_s:
        solid = {k: fr[k] for k in PRODUCTS}
        s = sum(solid.values())
        if s > 0:
            hv = hv_maynier(composition, cs.rate700_K_s, {k: v / s for k, v in solid.items()})
            warnings += maynier_range_warnings(composition, cs.rate700_K_s)
    if fr["austenite"] > 0.01:
        warnings.append(f"{100*fr['austenite']:.1f} % austenite left at end of curve")
    G = float(m.grain_size(np.array([tr.peak_aus[0]]))[0]) if np.isfinite(tr.peak_aus[0]) else float("nan")
    fin = lambda a: float(a[0]) if np.isfinite(a[0]) else None  # noqa: E731
    P, tp = fin(tr.hj_P), fin(tr.temper_peak)
    if tp is not None:
        warnings.append(f"martensite reheated to {tp:.0f} C (HJ P = {P:.0f}); hardness shown is as-quenched")
    return KineticResult(zone, cs.peak_C, G, cs.t85_s, cs.rate700_K_s, fr, starts, hv,
                         m.crit.to_dict(), warnings, P, tp)


def rosenthal_curve(t85_s, peak_C=1350.0, preheat_C=20.0, shape="3D", n=600):
    """Synthetic centre-line cycle with a given t8/5 (point or line source)."""
    T0 = preheat_C
    a, b = 1 / (500 - T0), 1 / (800 - T0)
    if peak_C <= 800:
        raise ValueError("peak must exceed 800 C for a t8/5 curve")
    if shape == "3D":
        B = t85_s / (a - b)
        tp, te = B / (peak_C - T0), B / 5.0
        temp = lambda t: T0 + B / t  # noqa: E731
    elif shape == "2D":
        A2 = t85_s / (a * a - b * b)
        tp, te = A2 / (peak_C - T0) ** 2, A2 / 25.0
        temp = lambda t: T0 + np.sqrt(A2 / t)  # noqa: E731
    else:
        raise ValueError("shape must be '2D' or '3D'")
    tc = np.geomspace(tp, te, n)
    t = np.concatenate(([0.0], tc))
    return t, np.concatenate(([T0], temp(tc)))


def cct_family(composition, t85_list, peak_C=1350.0, preheat_C=20.0, shape="2D",
               model=None, bs_model="kirkaldy", n=1500):
    """Run a family of synthetic weld cycles in one vectorised tracker.

    Returns per-curve times (s, measured from the Ae3 crossing on cooling),
    temperatures, start points of each product and final fractions: the data
    of a welding CCT diagram.
    """
    from .hardness import hv_maynier

    m = model or LiModel(composition, bs_model=bs_model)
    curves = [rosenthal_curve(t85, peak_C, preheat_C, shape, n=400) for t85 in t85_list]
    t_lo = min(c[0][1] for c in curves)
    t_hi = max(c[0][-1] for c in curves)
    grid = np.concatenate(([0.0], np.geomspace(t_lo * 0.5, t_hi, n)))
    temps = []
    for (tc, Tc) in curves:
        tp = tc[1]
        Ti = np.interp(grid, tc[1:], Tc[1:], left=np.nan, right=Tc[-1])
        ramp = grid < tp
        Ti[ramp] = preheat_C + (peak_C - preheat_C) * grid[ramp] / tp
        temps.append(Ti)
    temps = np.array(temps)
    tr = KineticTracker(m, (len(t85_list),))
    for j, tj in enumerate(grid):
        tr.update(tj, temps[:, j])
    fr = tr.fractions()
    out = []
    for i, t85 in enumerate(t85_list):
        tc, Tc = curves[i]
        cool = tc[1:]
        T = Tc[1:]
        t_ae3 = float(np.interp(m.Ae3, T[::-1], cool[::-1]))
        rate700 = float(np.interp(700.0, T[::-1], np.abs(np.gradient(T, cool))[::-1]))
        f = {k: float(v[i]) for k, v in fr.items()}
        solid = {k: f[k] for k in PRODUCTS}
        s = sum(solid.values())
        hv = hv_maynier(composition, rate700, {k: v / s for k, v in solid.items()})
        starts = {k: (float(tr.start_t[k][i]) - t_ae3, float(tr.start_T[k][i]))
                  for k in PRODUCTS if np.isfinite(tr.start_T[k][i])}
        sel = T <= m.Ae3 + 1e-9
        out.append({"t85_s": float(t85), "time_s": cool[sel] - t_ae3, "temp_C": T[sel],
                    "starts": starts, "fractions": f, "hv": hv, "rate700_K_s": rate700})
    return m, out
