"""Stage-1 empirical phase prediction from t8/5 (no kinetics).

Martensite fraction
    Yurioka, IIW Doc. IX-2058-03 (2003), Eqs. (2)-(10): HV is an arctan
    transition between 100 % martensite (t8/5 <= tM) and 0 % martensite
    (t8/5 >= tB). The martensite fraction used here is the same transition,
    fM = 1/2 - arctan(x)/2.2, x = 4 log(t85/tM)/log(tB/tM) - 2, clipped to
    [0, 1]. Those coefficients were fitted to WELD METAL with C < 0.10 %;
    applying them to a C-Mn HAZ is a DEMO extrapolation.

Bainite vs ferrite/pearlite split
    DEMO heuristic (no literature source): within the non-martensitic part,
    the ferrite+pearlite share rises log-linearly from 0 at the 50 %
    martensite time sqrt(tM tB) to 1 at fp_full_factor * tB. Pearlite is the
    para-equilibrium lever share C/0.77 of ferrite+pearlite. To be replaced
    by Kirkaldy-type kinetics in stage 2.

Intercritical zone
    Austenite fraction at peak is linear between Ac1 and Ac3 (DEMO); only
    that fraction transforms, the rest keeps the base ferrite/pearlite.
    Carbon enrichment of intercritical austenite is ignored.
"""
from dataclasses import asdict, dataclass, field
from math import atan, exp, log, sqrt, tanh

from .composition import Composition
from .critical import critical_temperatures
from .hardness import hv_maynier, maynier_range_warnings

EUTECTOID_C = 0.77
CGHAZ_LIMIT_C = 1100.0           # DEMO boundary between CGHAZ and FGHAZ
DH36_SOLIDUS_C = 1471.85         # same value as weldsim-cloud (literature)


def ce_yurioka_I(c):
    return c.C + c.Si / 24 + c.Mn / (2.88 * (1 + c.Mn)) + c.Ni / 30 + c.Cr / 16 + c.Mo / 8


def ce_yurioka_II(c):
    return (c.C + c.Si / 24 + c.Mn / (2.16 * (1 + c.Mn)) + c.Cu / 10 + c.Ni / 45
            + c.Cr / 10 + c.Mo / 5 + 2 * c.V + 2.2 * c.Nb / (1 + 5 * c.Nb) + c.Ti / 10)


def ce_yurioka_III(c):
    return c.C + c.Mn / (1.68 * (1 + c.Mn)) + c.Ni / 15 + c.Cr / 10 + c.Mo / 8


def critical_times(c):
    """tM (longest t8/5 for 100 % M) and tB (shortest t8/5 for 0 % M), s."""
    return exp(10.6 * ce_yurioka_I(c) - 4.8), exp(6.2 * ce_yurioka_III(c) + 0.74)


def hv_yurioka(c, t85):
    tM, tB = critical_times(c)
    HM = 884 * c.C + 294
    HB = 145 + 130 * tanh(2.65 * ce_yurioka_II(c) - 0.69)
    x = 4 * log(t85 / tM) / log(tB / tM) - 2
    return (HM + HB) / 2 - (HM - HB) / 2.2 * atan(x)


def martensite_fraction(c, t85):
    tM, tB = critical_times(c)
    x = 4 * log(t85 / tM) / log(tB / tM) - 2
    return min(1.0, max(0.0, 0.5 - atan(x) / 2.2))


def fp_share(c, t85, fp_full_factor=10.0):
    """DEMO: ferrite+pearlite share of the non-martensitic product."""
    tM, tB = critical_times(c)
    t_on, t_full = sqrt(tM * tB), fp_full_factor * tB
    if t85 <= t_on:
        return 0.0
    if t85 >= t_full:
        return 1.0
    return log(t85 / t_on) / log(t_full / t_on)


def zone_of(peak_C, crit, solidus_C=DH36_SOLIDUS_C):
    if peak_C >= solidus_C:
        return "FZ"
    if peak_C >= CGHAZ_LIMIT_C:
        return "CGHAZ"
    if peak_C >= crit.Ac3:
        return "FGHAZ"
    if peak_C >= crit.Ac1:
        return "ICHAZ"
    return "SCHAZ/BM"


@dataclass(frozen=True)
class PhaseResult:
    zone: str
    peak_C: float
    t85_s: float | None
    rate700_K_s: float | None
    austenite_fraction: float
    fractions: dict
    hv_maynier: float | None
    hv_yurioka: float | None
    critical: dict
    tM_s: float
    tB_s: float
    warnings: list = field(default_factory=list)

    def to_dict(self):
        return asdict(self)

    def percent(self):
        return {k: round(100 * v, 1) for k, v in self.fractions.items()}


def _base_fp(c):
    p = min(1.0, c.C / EUTECTOID_C)
    return {"ferrite": 1 - p, "pearlite": p}


def predict(composition: Composition, t85_s, rate700_K_s=None, peak_C=1350.0,
            solidus_C=DH36_SOLIDUS_C, fp_full_factor=10.0):
    """Predict phase fractions (0-1) and hardness for one material point.

    peak_C defaults to a CGHAZ peak so that a bare t8/5 query describes the
    fully austenitised HAZ next to the fusion line.
    """
    c = composition
    crit = critical_temperatures(c)
    tM, tB = critical_times(c)
    warnings = []
    zone = zone_of(peak_C, crit, solidus_C)
    if c.C >= 0.10:
        warnings.append("Yurioka IX-2058-03 coefficients fitted for weld metal C < 0.10 %: DEMO extrapolation")
    if zone == "FZ":
        warnings.append("FZ: base-metal composition used; filler dilution not modelled")
    if zone == "CGHAZ":
        warnings.append("Austenite grain growth not modelled (hardenability may be underestimated)")

    f_aus = min(1.0, max(0.0, (peak_C - crit.Ac1) / (crit.Ac3 - crit.Ac1)))
    base = _base_fp(c)
    if f_aus == 0.0:
        fr = {"ferrite": base["ferrite"], "pearlite": base["pearlite"],
              "bainite": 0.0, "martensite": 0.0}
        hv_m = None
        if rate700_K_s:
            hv_m = hv_maynier(c, rate700_K_s, fr)
        return PhaseResult(zone, peak_C, t85_s, rate700_K_s, 0.0, fr, hv_m, None,
                           crit.to_dict(), tM, tB,
                           warnings + ["Peak below Ac1: base microstructure kept (tempering not modelled)"])

    if t85_s is None or t85_s <= 0:
        raise ValueError("t8/5 must be positive for a point that austenitised")
    if not 5 <= t85_s <= 160:
        warnings.append(f"t8/5={t85_s:.3g} s outside Yurioka range 5-160 s")
    fM = martensite_fraction(c, t85_s)
    s_fp = fp_share(c, t85_s, fp_full_factor)
    rest = 1 - fM
    fB = rest * (1 - s_fp)
    fFP = rest * s_fp
    p = min(1.0, c.C / EUTECTOID_C)
    new = {"ferrite": fFP * (1 - p), "pearlite": fFP * p, "bainite": fB, "martensite": fM}
    fr = {k: f_aus * new[k] + (1 - f_aus) * base.get(k, 0.0) for k in new}
    total = sum(fr.values())
    fr = {k: v / total for k, v in fr.items()}

    hv_m = None
    if rate700_K_s is not None:
        hv_m = hv_maynier(c, rate700_K_s, fr)
        warnings += maynier_range_warnings(c, rate700_K_s)
    hv_y = hv_yurioka(c, t85_s) if f_aus == 1.0 else None
    if f_aus < 1.0:
        warnings.append("Intercritical: linear austenite fraction and no C enrichment (DEMO)")
    return PhaseResult(zone, peak_C, t85_s, rate700_K_s, f_aus, fr, hv_m, hv_y,
                       crit.to_dict(), tM, tB, warnings)
