"""Vickers hardness models.

Maynier, Jungmann and Dollet (1978), in "Hardenability Concepts with
Applications to Steels", TMS-AIME, pp. 518-545. Coefficients transcribed
from the MAP_STEEL_HARDP source (Univ. Cambridge), including its sign
correction of the bainite constant (-323). Vr is the cooling rate at 700 C
in K/h. MAP bounds: C 0.1-0.5, Si 0-1, Mn 0-2, Ni 0-4, Mo 0-1, Cr 0-3,
V 0-0.2 wt%, rate 0-900 K/s.
"""
from math import log10


def _lg(rate_K_s):
    if rate_K_s is None or rate_K_s <= 0:
        raise ValueError("cooling rate at 700 C must be positive (K/s)")
    return log10(rate_K_s * 3600.0)


def hv_martensite(c, rate_K_s):
    return (127 + 949 * c.C + 27 * c.Si + 11 * c.Mn + 8 * c.Ni + 16 * c.Cr
            + 16 * c.Mo + 21 * _lg(rate_K_s))


def hv_bainite(c, rate_K_s):
    return (-323 + 185 * c.C + 330 * c.Si + 153 * c.Mn + 65 * c.Ni + 144 * c.Cr
            + 191 * c.Mo + (89 + 53 * c.C - 55 * c.Si - 22 * c.Mn - 10 * c.Ni
                            - 20 * c.Cr - 33 * c.Mo) * _lg(rate_K_s))


def hv_ferrite_pearlite(c, rate_K_s):
    return (42 + 223 * c.C + 30 * c.Mn + 12.6 * c.Ni + 7 * c.Cr + 19 * c.Mo
            + (10 - 19 * c.Si + 4 * c.Ni + 8 * c.Cr + 130 * c.V) * _lg(rate_K_s))


def maynier_range_warnings(c, rate_K_s):
    w = []
    for el, lo, hi in (("C", 0.1, 0.5), ("Si", 0, 1), ("Mn", 0, 2), ("Ni", 0, 4),
                       ("Mo", 0, 1), ("Cr", 0, 3), ("V", 0, 0.2)):
        v = getattr(c, el)
        if not lo <= v <= hi:
            w.append(f"Maynier: {el}={v} outside {lo}-{hi} wt%")
    if c.Mn + c.Ni + c.Cr + c.Mo > 5:
        w.append("Maynier: Mn+Ni+Cr+Mo > 5 wt%")
    if rate_K_s > 900:
        w.append("Maynier: cooling rate above 900 K/s")
    return w


def hv_maynier(c, rate_K_s, fractions):
    """Phase-fraction weighted hardness. `fractions` has keys
    martensite, bainite, ferrite, pearlite (sum 1)."""
    return (fractions["martensite"] * hv_martensite(c, rate_K_s)
            + fractions["bainite"] * hv_bainite(c, rate_K_s)
            + (fractions["ferrite"] + fractions["pearlite"])
            * hv_ferrite_pearlite(c, rate_K_s))
