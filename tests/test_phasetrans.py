import json
import math

import numpy as np
import pytest

from phasetrans import (DH36_TYPICAL, Composition, ThermalTracker, critical_temperatures,
                        heat_input_kJ_mm, predict, summarize_cycle, t85_en1011)
from phasetrans.cli import main
from phasetrans.hardness import hv_bainite, hv_ferrite_pearlite, hv_martensite
from phasetrans.transform import critical_times, martensite_fraction

KEYS = ("ferrite", "pearlite", "bainite", "martensite")


def test_composition_validation():
    with pytest.raises(ValueError):
        Composition(C=-0.1)
    with pytest.raises(ValueError):
        Composition.from_dict({"C": 0.1, "Xx": 1})
    c = Composition.from_dict(DH36_TYPICAL.to_dict())
    assert c == DH36_TYPICAL


def test_carbon_equivalents_hand_values():
    c = DH36_TYPICAL
    assert c.ce_iiw == pytest.approx(0.14 + 1.40 / 6 + 0.025 / 5 + 0.04 / 15)
    assert c.pcm == pytest.approx(0.14 + 0.01 + 1.44 / 20 + 0.02 / 60 + 0.005 / 15)


def test_critical_temperatures_hand_values():
    t = critical_temperatures(Composition(C=0.2, Mn=1.0, Si=0.3))
    assert t.Ac1 == pytest.approx(723 - 10.7 + 29.1 * 0.3)
    assert t.Ac3 == pytest.approx(910 - 203 * math.sqrt(0.2) + 44.7 * 0.3 - 30)
    assert t.Ms == pytest.approx(539 - 423 * 0.2 - 30.4)
    assert t.Bs == pytest.approx(830 - 54 - 90)


def test_maynier_matches_map_example():
    # Term-by-term check of the MAP_STEEL_HARDP equations at 1 K/s (3600 K/h).
    c = Composition(C=0.2, Mn=1.0)
    lg = math.log10(3600)
    assert hv_bainite(c, 1.0) == pytest.approx(-323 + 37 + 153 + (89 + 10.6 - 22) * lg)
    assert hv_martensite(c, 1.0) == pytest.approx(127 + 189.8 + 11 + 21 * lg)
    assert hv_ferrite_pearlite(c, 1.0) == pytest.approx(42 + 44.6 + 30 + 10 * lg)


def test_martensite_fraction_limits_and_monotonic():
    c = DH36_TYPICAL
    tM, tB = critical_times(c)
    assert martensite_fraction(c, tM) == pytest.approx(1.0, abs=0.01)
    assert martensite_fraction(c, tB) == pytest.approx(0.0, abs=0.01)
    ts = np.logspace(-1, 3, 50)
    fm = [martensite_fraction(c, t) for t in ts]
    assert all(a >= b for a, b in zip(fm, fm[1:]))


@pytest.mark.parametrize("t85", [0.5, 3, 10, 30, 100, 500])
def test_fractions_sum_to_one(t85):
    r = predict(DH36_TYPICAL, t85, 20.0)
    assert sum(r.fractions.values()) == pytest.approx(1.0)
    assert all(0 <= r.fractions[k] <= 1 for k in KEYS)


def test_slow_cooling_gives_soft_ferrite_pearlite():
    fast = predict(DH36_TYPICAL, 2.0, 150.0)
    slow = predict(DH36_TYPICAL, 600.0, 0.5)
    assert fast.fractions["martensite"] > 0.5
    assert slow.fractions["martensite"] == 0
    assert slow.fractions["ferrite"] + slow.fractions["pearlite"] == pytest.approx(1.0)
    assert fast.hv_maynier > slow.hv_maynier


def test_zones_and_intercritical():
    crit = critical_temperatures(DH36_TYPICAL)
    assert predict(DH36_TYPICAL, 10, 30, peak_C=1500).zone == "FZ"
    assert predict(DH36_TYPICAL, 10, 30, peak_C=1200).zone == "CGHAZ"
    assert predict(DH36_TYPICAL, 10, 30, peak_C=crit.Ac3 + 10).zone == "FGHAZ"
    mid = predict(DH36_TYPICAL, 10, 30, peak_C=(crit.Ac1 + crit.Ac3) / 2)
    assert mid.zone == "ICHAZ" and mid.austenite_fraction == pytest.approx(0.5)
    base = predict(DH36_TYPICAL, None, None, peak_C=400)
    assert base.zone == "SCHAZ/BM" and base.fractions["martensite"] == 0


def test_heat_input_and_en1011():
    q = heat_input_kJ_mm(230, 24, 2.5, 0.7)
    assert q == pytest.approx(1.5456)
    r = t85_en1011(q, 12, 20, "bead_on_plate")
    a, b = 1 / 480, 1 / 780
    assert r.t85_3d_s == pytest.approx(6600 * q * (a - b))
    assert r.t85_2d_s == pytest.approx(4214e5 * q ** 2 / 144 * (a * a - b * b))
    assert r.regime == "2D" and r.t85_s == r.t85_2d_s
    thick = t85_en1011(q, 60, 20)
    assert thick.regime == "3D"
    # 3D rate at 700 C: dT/dt = (T-T0)^2 (1/a-1/b)/t85
    assert thick.rate700_K_s == pytest.approx(680 ** 2 * (a - b) / thick.t85_s)


def test_en1011_rate_matches_numeric_line_source():
    r = t85_en1011(1.0, 8, 20)
    assert r.regime == "2D"
    # line source T-T0 = A/sqrt(t): rebuild and check the rate numerically
    A2 = r.t85_s / (1 / 480 ** 2 - 1 / 780 ** 2)
    t = np.linspace(0.05, 200, 400001)
    T = 20 + np.sqrt(A2 / t)
    s = summarize_cycle(t, T)
    assert s.t85_s == pytest.approx(r.t85_s, rel=1e-4)
    assert s.rate700_K_s == pytest.approx(r.rate700_K_s, rel=1e-3)


def synthetic_multipass():
    t = np.linspace(0, 400, 40001)
    T = 20 + 1380 * np.exp(-t / 8.0)            # pass 1: through 800 and 500
    T += np.where(t > 200, 600 * np.exp(-(t - 200) / 10.0), 0)  # reheat 20->~640 C
    return t, T


def test_reheat_below_800_does_not_change_t85():
    t, T = synthetic_multipass()
    s = summarize_cycle(t, T)
    expected = 8.0 * math.log(780 / 480)
    assert s.t85_s == pytest.approx(expected, rel=1e-4)


def test_reheat_above_800_restarts():
    t = np.linspace(0, 400, 40001)
    T = 20 + 1380 * np.exp(-t / 8.0) + np.where(t > 200, 1300 * np.exp(-(t - 200) / 20.0), 0)
    s = summarize_cycle(t, T)
    # second pass dominates: ~20*ln(T ratios) with small pass-1 residue
    assert s.t85_s == pytest.approx(20 * math.log(780 / 480), rel=0.02)


def test_tracker_matches_cycle_summary():
    t, T = synthetic_multipass()
    t2 = np.linspace(0, 400, 40001)
    T2 = 20 + 1380 * np.exp(-t2 / 30.0)
    tr = ThermalTracker((2,))
    for i in range(t.size):
        tr.update(t[i], np.array([T[i], T2[i]]))
    for j, (tt, TT) in enumerate(((t, T), (t2, T2))):
        s = summarize_cycle(tt, TT)
        assert tr.t85[j] == pytest.approx(s.t85_s, rel=1e-9)
        assert tr.rate700[j] == pytest.approx(s.rate700_K_s, rel=1e-9)
        assert tr.peak[j] == pytest.approx(s.peak_C)
    pm = tr.phase_map(DH36_TYPICAL)
    total = sum(pm[k] for k in KEYS)
    assert np.allclose(total, 1.0)
    assert pm["martensite"][0] > pm["martensite"][1]


def test_cli_writes_report(tmp_path, capsys):
    assert main(["--weld", "--efficiency", "0.7", "--joint", "fillet_t_joint",
                 "--output", str(tmp_path)]) == 0
    rep = json.loads((tmp_path / "report.json").read_text())
    assert rep["result"]["zone"] == "CGHAZ"
    assert (tmp_path / "phase_vs_t85.png").stat().st_size > 1000
    assert "Fasa (%)" in capsys.readouterr().out


def test_cli_curve(tmp_path):
    t, T = synthetic_multipass()
    f = tmp_path / "c.csv"
    f.write_text("time_s,temp_C\n" + "\n".join(f"{a},{b}" for a, b in zip(t[::10], T[::10])))
    assert main(["--curve", str(f), "--output", str(tmp_path / "o")]) == 0
    assert (tmp_path / "o" / "cooling_curve.png").exists()


def test_a36_preset_and_cli(tmp_path, capsys):
    from phasetrans import A36_TYPICAL, PRESETS
    assert PRESETS["a36"] is A36_TYPICAL
    assert A36_TYPICAL.C <= 0.25 and A36_TYPICAL.Si <= 0.40
    assert main(["--t85", "10", "--steel", "a36", "--output", str(tmp_path)]) == 0
    rep = json.loads((tmp_path / "report.json").read_text())
    assert rep["composition"]["name"].startswith("A36")
    assert "A36" in capsys.readouterr().out
