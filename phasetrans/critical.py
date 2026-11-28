"""Empirical transformation temperatures (degrees Celsius).

Ac1, Ac3, Ms: K. W. Andrews, JISI 203 (1965) 721-727.
Bs: W. Steven and A. G. Haynes, JISI 183 (1956) 349-359.

These are slow-heating values. Fast weld heating raises Ac1/Ac3 by tens of
kelvin; that shift is not modelled here.
"""
from dataclasses import asdict, dataclass
from math import sqrt


@dataclass(frozen=True)
class CriticalTemperatures:
    Ac1: float
    Ac3: float
    Bs: float
    Ms: float

    def to_dict(self):
        return asdict(self)


def ac1(c):
    return (723 - 10.7 * c.Mn - 16.9 * c.Ni + 29.1 * c.Si + 16.9 * c.Cr
            + 290 * c.As + 6.38 * c.W)


def ac3(c):
    return (910 - 203 * sqrt(c.C) - 15.2 * c.Ni + 44.7 * c.Si + 104 * c.V
            + 31.5 * c.Mo + 13.1 * c.W - 30 * c.Mn - 11 * c.Cr - 20 * c.Cu
            + 700 * c.P + 400 * c.Al + 120 * c.As + 400 * c.Ti)


def ms(c):
    return 539 - 423 * c.C - 30.4 * c.Mn - 17.7 * c.Ni - 12.1 * c.Cr - 7.5 * c.Mo


def bs(c):
    return 830 - 270 * c.C - 90 * c.Mn - 37 * c.Ni - 70 * c.Cr - 83 * c.Mo


def critical_temperatures(c):
    t = CriticalTemperatures(Ac1=ac1(c), Ac3=ac3(c), Bs=bs(c), Ms=ms(c))
    if not t.Ac3 > t.Ac1:
        raise ValueError("composition gives Ac3 <= Ac1; outside model range")
    return t
