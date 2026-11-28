"""Cooling-time t8/5 and cooling rate at 700 C.

Two routes:
* from a thermal cycle T(t), e.g. exported by weldsim-cloud;
* analytically from welding parameters (EN 1011-2 Annex D, method A).
"""
from dataclasses import asdict, dataclass

import numpy as np


@dataclass(frozen=True)
class CoolingSummary:
    peak_C: float
    peak_time_s: float
    t85_s: float | None
    rate700_K_s: float | None
    source: str

    def to_dict(self):
        return asdict(self)


def _down_crossings(t, T, level):
    """Interpolated times and segment indices of downward crossings."""
    above = T >= level
    idx = np.nonzero(above[:-1] & ~above[1:])[0]
    times = t[idx] + (T[idx] - level) * (t[idx + 1] - t[idx]) / (T[idx] - T[idx + 1])
    return times, idx


def summarize_cycle(time_s, temp_C):
    """Peak temperature, t8/5 and dT/dt at 700 C of the final cooling pass.

    For multi-pass histories the last downward crossing of 800 C is used,
    i.e. the cooling that determines the final transformation products; the
    700 and 500 C crossings are the first ones after it. A later reheat that
    stays below 800 C does not restart the t8/5 measurement.
    """
    t = np.asarray(time_s, dtype=float)
    T = np.asarray(temp_C, dtype=float)
    if t.ndim != 1 or t.shape != T.shape or t.size < 2:
        raise ValueError("time and temperature must be 1D arrays of equal length >= 2")
    if not np.all(np.isfinite(t)) or not np.all(np.isfinite(T)):
        raise ValueError("time and temperature must be finite")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    ip = int(np.argmax(T))
    t85, rate = None, None
    c800, _ = _down_crossings(t, T, 800.0)
    if c800.size:
        t800 = c800[-1]
        c500, _ = _down_crossings(t, T, 500.0)
        after = c500[c500 > t800]
        if after.size:
            t85 = float(after[0] - t800)
        c700, i700 = _down_crossings(t, T, 700.0)
        sel = c700 > t800
        if np.any(sel):
            i = int(i700[sel][0])
            rate = float((T[i] - T[i + 1]) / (t[i + 1] - t[i]))
    return CoolingSummary(float(T[ip]), float(t[ip]), t85, rate, "thermal cycle")


# ----- EN 1011-2 Annex D (method A) ------------------------------------
ARC_EFFICIENCY = {"SAW": 1.0, "SMAW": 0.8, "GMAW": 0.8, "FCAW": 0.8,
                  "GTAW": 0.6, "PAW": 0.6}

# Shape factors (F2 for 2D, F3 for 3D heat flow) from EN 1011-2 Table D.1.
JOINT_FACTORS = {
    "bead_on_plate": (1.0, 1.0),
    "butt_between_runs": (0.9, 0.9),
    "fillet_corner": (0.9, 0.67),
    "fillet_t_joint": (0.67, 0.67),
}


def heat_input_kJ_mm(current_A, voltage_V, speed_mm_s, efficiency):
    if min(current_A, voltage_V, speed_mm_s) <= 0 or not 0 < efficiency <= 1:
        raise ValueError("current, voltage, speed must be > 0 and 0 < efficiency <= 1")
    return efficiency * current_A * voltage_V / speed_mm_s / 1000.0


@dataclass(frozen=True)
class AnalyticT85:
    heat_input_kJ_mm: float
    t85_3d_s: float
    t85_2d_s: float
    transition_thickness_mm: float
    regime: str
    t85_s: float
    rate700_K_s: float

    def to_dict(self):
        return asdict(self)


def t85_en1011(heat_input, thickness_mm, preheat_C=20.0, joint="bead_on_plate"):
    """t8/5 after EN 1011-2 Annex D, with cooling rate at 700 C.

    The rate at 700 C follows from the same point-source (3D) or line-source
    (2D) solution that underlies the t8/5 formula.
    """
    if joint not in JOINT_FACTORS:
        raise ValueError(f"joint must be one of {sorted(JOINT_FACTORS)}")
    if heat_input <= 0 or thickness_mm <= 0:
        raise ValueError("heat input and thickness must be positive")
    T0 = float(preheat_C)
    if not -50 <= T0 < 500:
        raise ValueError("preheat must be between -50 and 500 C")
    F2, F3 = JOINT_FACTORS[joint]
    a, b = 1 / (500 - T0), 1 / (800 - T0)
    t3 = (6700 - 5 * T0) * heat_input * (a - b) * F3
    t2 = (4300 - 4.3 * T0) * 1e5 * heat_input ** 2 / thickness_mm ** 2 * (a * a - b * b) * F2
    dt = np.sqrt((4300 - 4.3 * T0) * F2 / ((6700 - 5 * T0) * F3)
                 * 1e5 * heat_input * (a + b))
    dT = 700 - T0
    if thickness_mm < dt:
        regime, t85 = "2D", t2
        rate = dT ** 3 * (a * a - b * b) / (2 * t85)
    else:
        regime, t85 = "3D", t3
        rate = dT ** 2 * (a - b) / t85
    return AnalyticT85(heat_input, float(t3), float(t2), float(dt), regime,
                       float(t85), float(rate))
