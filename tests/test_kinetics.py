import numpy as np
import pytest

from phasetrans import DH36_TYPICAL
from phasetrans.kinetics import (S_START, KineticTracker, LiModel, bs_kirkaldy, cct_family,
                                 grain_size_from_peak, rosenthal_curve, s_integral,
                                 simulate_cycle)

PRODUCTS = ("ferrite", "pearlite", "bainite", "martensite")


def test_li_coefficients_hand_value():
    c = DH36_TYPICAL
    m = LiModel(c)
    T, G = 700.0, 4.0
    fT = np.exp(-27.5 / (1.98720425864083e-3 * 973.15))
    lnF = 1 + 6.31 * 0.14 + 1.78 * 1.40 + 0.31 * 0.30 + 1.12 * 0.02 + 2.70 * 0.02 + 4.06 * 0.005
    expected = 2 ** (0.41 * G) * np.exp(-lnF) * fT * (m.Ae3 - T) ** 3
    kF, kP, kB = m.rates(np.array([T]), G)
    assert kF[0] == pytest.approx(expected, rel=1e-12)
    assert kB[0] == 0.0                     # above Bs
    assert m.Bs == pytest.approx(bs_kirkaldy(c))


def test_s_integral():
    # small X: g ~ x^0.4, S ~ X^0.6/0.6
    assert s_integral(1e-4) == pytest.approx(1e-4 ** 0.6 / 0.6, rel=1e-3)
    assert s_integral(0.5) > s_integral(0.1) > S_START


def test_grain_table():
    assert list(grain_size_from_peak([1450, 1350, 1250, 1150, 1050, 900])) == [3, 4, 5, 7, 8, 10]


def quench_and_hold(T_hold, hold_s, peak=1350.0):
    m = LiModel(DH36_TYPICAL)
    tr = KineticTracker(m, (1,))
    tr.update(0.0, np.array([20.0]))
    tr.update(10.0, np.array([peak]))
    tr.update(10.0 + 1e-7, np.array([T_hold]))      # practically instant quench
    t = 10.0 + 1e-7
    times = 10.0 + 1e-7 + np.geomspace(1e-4, hold_s, 4000)
    for ti in times:
        tr.update(ti, np.array([T_hold]))
    return m, tr, t


def test_isothermal_start_matches_ttt():
    m, tr, t0 = quench_and_hold(700.0, 1e5)
    G = float(m.grain_size(np.array([1350.0]))[0])
    ts, _ = m.ttt(G, np.array([700.0]))["ferrite"]
    assert tr.start_t["ferrite"][0] - t0 == pytest.approx(ts[0], rel=0.01)
    # long hold at 700 C: ferrite to its cap, rest becomes pearlite (T < Ae1)
    assert tr.F[0] == pytest.approx(m.F_max, rel=1e-3)
    assert tr.F[0] + tr.P[0] == pytest.approx(1.0, abs=1e-3)


def test_isothermal_half_time():
    m, tr, t0 = quench_and_hold(780.0, 600.0)   # above Ae1: ferrite only
    G = float(m.grain_size(np.array([1350.0]))[0])
    kF = m.rates(np.array([780.0]), G)[0][0]
    t_half = s_integral(0.5) / kF
    assert 600.0 > t_half
    # replay to t_half
    m2, tr2, t02 = quench_and_hold(780.0, t_half)
    cap = m.F_max * (m.Ae3 - 780.0) / (m.Ae3 - m.Ae1)
    assert tr2.F[0] / m.F_max == pytest.approx(min(0.5, cap / m.F_max), rel=0.03)


@pytest.mark.parametrize("t85", [0.5, 3, 12.6, 60, 300])
def test_conservation(t85):
    t, T = rosenthal_curve(t85, shape="2D")
    r = simulate_cycle(DH36_TYPICAL, t, T)
    assert sum(r.fractions.values()) == pytest.approx(1.0, abs=1e-9)
    assert all(v >= -1e-12 for v in r.fractions.values())


def test_monotonic_in_cooling_time():
    m, curves = cct_family(DH36_TYPICAL, [0.5, 2, 5, 12.6, 30, 100])
    M = [c["fractions"]["martensite"] for c in curves]
    F = [c["fractions"]["ferrite"] for c in curves]
    hv = [c["hv"] for c in curves]
    assert all(a >= b - 1e-9 for a, b in zip(M, M[1:]))
    assert all(a <= b + 1e-9 for a, b in zip(F, F[1:]))
    assert all(a > b for a, b in zip(hv, hv[1:]))
    assert M[0] > 0.9 and F[-1] > 0.7


def test_family_matches_single_cycle():
    _, curves = cct_family(DH36_TYPICAL, [3.0, 12.6])
    for c in curves:
        t, T = rosenthal_curve(c["t85_s"], shape="2D")
        r = simulate_cycle(DH36_TYPICAL, t, T)
        for k in PRODUCTS:
            assert c["fractions"][k] == pytest.approx(r.fractions[k], abs=0.02)


def test_steven_haynes_bs_gives_more_bainite():
    t, T = rosenthal_curve(2.0, shape="2D")
    k = simulate_cycle(DH36_TYPICAL, t, T, bs_model="kirkaldy")
    s = simulate_cycle(DH36_TYPICAL, t, T, bs_model="steven_haynes")
    assert s.fractions["bainite"] > k.fractions["bainite"]
    assert k.fractions["martensite"] > s.fractions["martensite"]


def test_no_change_below_ac1_and_intercritical_reheat():
    m = LiModel(DH36_TYPICAL)
    base = m.base_fractions()
    tr = KineticTracker(m, (2,))
    t = np.linspace(0, 400, 4001)
    cold = 20 + 600 * np.exp(-((t - 50) / 10) ** 2)                 # peak 620 < Ac1
    mid = (m.Ae1 + m.Ae3) / 2
    warm = 20 + (mid - 20) * np.exp(-((t - 50) / 10) ** 2)          # intercritical
    for ti, a, b in zip(t, cold, warm):
        tr.update(ti, np.array([a, b]))
    fr = tr.fractions()
    assert fr["ferrite"][0] == pytest.approx(base["ferrite"])
    assert fr["pearlite"][0] == pytest.approx(base["pearlite"])
    total = sum(fr[k][1] for k in fr)
    assert total == pytest.approx(1.0)
    assert fr["ferrite"][1] >= 0.5 * base["ferrite"] - 1e-9     # untransformed half kept


def test_full_reaustenitisation_resets():
    m = LiModel(DH36_TYPICAL)
    t1, T1 = rosenthal_curve(1.0, shape="2D")       # first pass: martensite
    t2, T2 = rosenthal_curve(100.0, shape="2D")     # second pass: slow, full reaustenitise
    t = np.concatenate((t1, t1[-1] + 1 + t2))
    T = np.concatenate((T1, T2))
    r = simulate_cycle(DH36_TYPICAL, t, T)
    r2 = simulate_cycle(DH36_TYPICAL, t2, T2)
    for k in PRODUCTS:
        assert r.fractions[k] == pytest.approx(r2.fractions[k], abs=0.01)


def test_substep_refinement_converged(monkeypatch):
    ts = [1, 5, 12.6, 60]
    _, coarse = cct_family(DH36_TYPICAL, ts)
    monkeypatch.setattr(KineticTracker, "MAX_DT_K", 0.5)
    monkeypatch.setattr(KineticTracker, "MAX_DX", 0.005)
    _, fine = cct_family(DH36_TYPICAL, ts)
    for a, b in zip(coarse, fine):
        for k in a["fractions"]:
            assert a["fractions"][k] == pytest.approx(b["fractions"][k], abs=0.01)


def test_numeric_bs_override():
    m = LiModel(DH36_TYPICAL, bs_model=531.0)
    assert m.Bs == 531.0
    with pytest.raises(ValueError):
        LiModel(DH36_TYPICAL, bs_model="unknown")
    t, T = rosenthal_curve(2.0, shape="2D")
    low = simulate_cycle(DH36_TYPICAL, t, T, bs_model=531.0)
    std = simulate_cycle(DH36_TYPICAL, t, T)
    assert low.fractions["martensite"] > std.fractions["martensite"]


def test_hollomon_jaffe_isothermal():
    # martensite then an isothermal hold: P must equal T (18 + log10 t_h)
    from phasetrans.kinetics import HJ_C
    m = LiModel(DH36_TYPICAL)
    tr = KineticTracker(m, (1,))
    tr.update(0.0, np.array([20.0]))
    tr.update(10.0, np.array([1350.0]))
    tr.update(10.0 + 1e-6, np.array([25.0]))          # instant quench: ~100 % M
    assert tr.M[0] > 0.9
    # the near-instant quench contributes a negligible equivalent time (< 1 s at 100 C)
    assert 10 ** (tr.hj_P[0] / 373.15 - HJ_C) * 3600 < 1.0
    tr.update(20.0, np.array([25.0]))
    tr.update(20.0 + 1e-6, np.array([600.0]))
    hold = 3600.0
    for ti in np.linspace(20.0 + 1e-6, 20.0 + hold, 200)[1:]:
        tr.update(ti, np.array([600.0]))
    expected = 873.15 * (HJ_C + np.log10(1.0))
    assert tr.hj_P[0] == pytest.approx(expected, rel=2e-3)
    assert tr.temper_peak[0] == pytest.approx(600.0)


def test_tempering_reported_and_reset():
    t1, T1 = rosenthal_curve(1.0, shape="2D")
    t2 = np.linspace(0, 600, 601)
    reheat = 20 + 630 * np.exp(-((t2 - 30) / 15) ** 2)          # below Ac1
    full = 20 + 1330 * np.exp(-((t2 - 30) / 15) ** 2)           # re-austenitises
    r1 = simulate_cycle(DH36_TYPICAL, t1, T1)
    r2 = simulate_cycle(DH36_TYPICAL, np.concatenate((t1, t1[-1] + 1 + t2)), np.concatenate((T1, reheat)))
    assert r1.temper_peak_C is None and r2.temper_peak_C == pytest.approx(650, abs=1)
    assert r2.tempering_P > r1.tempering_P
    r3 = simulate_cycle(DH36_TYPICAL, np.concatenate((t1, t1[-1] + 1 + t2)), np.concatenate((T1, full)))
    assert r3.temper_peak_C is None                                  # history reset by re-austenitising


@pytest.mark.parametrize("t85", [3.0, 10.0, 30.0, 100.0])
def test_pearlite_carbon_balance(t85):
    from phasetrans import A36_TYPICAL
    t, T = rosenthal_curve(t85, shape="2D")
    for comp in (A36_TYPICAL, DH36_TYPICAL):
        f = simulate_cycle(comp, t, T).fractions
        assert 0.0218 * f["ferrite"] + 0.77 * f["pearlite"] <= comp.C + 1e-9
