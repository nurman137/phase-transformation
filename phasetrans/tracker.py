"""Streaming per-cell thermal tracker for coupling with a field solver.

Feed it the temperature field after every accepted time step (for example
from weldsim-cloud's ``accepted_observer``). It keeps only peak temperature
and the last downward crossings of 800, 700 and 500 C per cell, so memory is
O(cells) instead of O(cells x steps).
"""
import numpy as np

from .transform import predict


class ThermalTracker:
    LEVELS = (800.0, 700.0, 500.0)

    def __init__(self, shape):
        self.shape = tuple(np.atleast_1d(shape)) if np.ndim(shape) else (int(shape),)
        self.peak = np.full(self.shape, -np.inf)
        self.cross = {L: np.full(self.shape, np.nan) for L in self.LEVELS}
        self.rate700 = np.full(self.shape, np.nan)
        self._t = None
        self._T = None

    def update(self, time_s, temp_C):
        T = np.asarray(temp_C, dtype=float)
        if T.shape != self.shape:
            raise ValueError(f"field shape {T.shape} != tracker shape {self.shape}")
        t = float(time_s)
        if self._t is not None:
            if t <= self._t:
                raise ValueError("time must increase between updates")
            T0, dt = self._T, t - self._t
            # re-heating to 800 C or above restarts the cooling record
            reheated = (T0 < 800.0) & (T >= 800.0)
            for L in self.LEVELS:
                self.cross[L][reheated] = np.nan
            self.rate700[reheated] = np.nan
            for L in self.LEVELS:
                hit = (T0 >= L) & (T < L)
                if L < 800.0:
                    # only the first crossing after the last 800 C crossing
                    hit &= np.isfinite(self.cross[800.0]) | ((T0 >= 800.0) & (T < 800.0))
                    hit &= np.isnan(self.cross[L])
                else:
                    # a new 800 C crossing invalidates older lower crossings
                    for low in self.LEVELS[1:]:
                        self.cross[low][hit] = np.nan
                    self.rate700[hit] = np.nan
                if np.any(hit):
                    frac = (T0[hit] - L) / (T0[hit] - T[hit])
                    self.cross[L][hit] = self._t + frac * dt
                    if L == 700.0:
                        self.rate700[hit] = (T0[hit] - T[hit]) / dt
        np.maximum(self.peak, T, out=self.peak)
        self._t, self._T = t, T.copy()

    @property
    def t85(self):
        d = self.cross[500.0] - self.cross[800.0]
        return np.where(d > 0, d, np.nan)

    def phase_map(self, composition, **kwargs):
        """Arrays of phase fractions (0-1), zone labels and hardness."""
        keys = ("ferrite", "pearlite", "bainite", "martensite")
        out = {k: np.full(self.shape, np.nan) for k in keys}
        out["hv"] = np.full(self.shape, np.nan)
        out["zone"] = np.empty(self.shape, dtype=object)
        t85 = self.t85
        for idx in np.ndindex(self.shape):
            pk = float(self.peak[idx])
            tt = float(t85[idx]) if np.isfinite(t85[idx]) else None
            rr = float(self.rate700[idx]) if np.isfinite(self.rate700[idx]) else None
            try:
                r = predict(composition, tt, rr, peak_C=pk, **kwargs)
            except ValueError:
                out["zone"][idx] = "incomplete"
                continue
            for k in keys:
                out[k][idx] = r.fractions[k]
            out["hv"][idx] = r.hv_maynier if r.hv_maynier is not None else np.nan
            out["zone"][idx] = r.zone
        return out
