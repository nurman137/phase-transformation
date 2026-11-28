"""Command line: python -m phasetrans ..."""
import argparse
import csv
import json
from pathlib import Path

from .composition import PRESETS, Composition
from .cooling import (ARC_EFFICIENCY, JOINT_FACTORS, heat_input_kJ_mm,
                      summarize_cycle, t85_en1011)
from .transform import DH36_SOLIDUS_C, predict

CCT_T85 = (0.5, 1, 2, 3, 5, 8, 12.6, 20, 30, 50, 80, 150, 300)


def read_curve(path):
    t, T = [], []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            t.append(float(row["time_s"]))
            T.append(float(row["temp_C"]))
    return t, T


def _bs_arg(text):
    if text in ("kirkaldy", "steven_haynes"):
        return text
    try:
        return float(text)
    except ValueError:
        raise argparse.ArgumentTypeError("use kirkaldy, steven_haynes or a temperature in C")


def build_parser():
    p = argparse.ArgumentParser(prog="phasetrans",
                                description="Weld HAZ phase prediction (DEMO, not validated)")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--t85", type=float, help="cooling time 800-500 C (s)")
    src.add_argument("--curve", help="CSV with columns time_s,temp_C")
    src.add_argument("--weld", action="store_true", help="analytic t8/5 from weld parameters (EN 1011-2)")
    p.add_argument("--model", default="kinetic", choices=("kinetic", "empirical"),
                   help="kinetic = Li (1998) TTT + additivity (stage 2); empirical = Yurioka (stage 1)")
    p.add_argument("--bs-model", default="kirkaldy", type=_bs_arg,
                   help="bainite start for the kinetic model: kirkaldy, steven_haynes or a value in C")
    p.add_argument("--shape", choices=("2D", "3D"),
                   help="synthetic cycle shape for --t85 (default 3D; --weld uses its regime)")
    p.add_argument("--rate700", type=float, help="cooling rate at 700 C (K/s), with --t85 (empirical)")
    p.add_argument("--peak", type=float, default=1350.0, help="peak temperature (C), with --t85 or --weld")
    p.add_argument("--current", type=float, default=230.0)
    p.add_argument("--voltage", type=float, default=24.0)
    p.add_argument("--speed", type=float, default=2.5, help="travel speed (mm/s)")
    p.add_argument("--process", default="SMAW", choices=sorted(ARC_EFFICIENCY))
    p.add_argument("--efficiency", type=float, help="override arc efficiency")
    p.add_argument("--thickness", type=float, default=12.0, help="plate thickness (mm)")
    p.add_argument("--preheat", type=float, default=20.0, help="preheat / interpass (C)")
    p.add_argument("--joint", default="bead_on_plate", choices=sorted(JOINT_FACTORS))
    p.add_argument("--steel", default="dh36", choices=sorted(PRESETS),
                   help="typical composition preset (DEMO), ignored with --composition")
    p.add_argument("--composition", help="JSON file with wt%% (overrides --steel)")
    p.add_argument("--solidus", type=float, default=DH36_SOLIDUS_C)
    p.add_argument("--output", help="directory for report.json and figures")
    return p


def run(args):
    comp = PRESETS[args.steel]
    if args.composition:
        comp = Composition.from_dict(json.loads(Path(args.composition).read_text()))
    info = {}
    curve = None
    shape = args.shape or "3D"
    if args.curve:
        curve = read_curve(args.curve)
        cs = summarize_cycle(*curve)
        info["cooling"] = cs.to_dict()
        t85, rate, peak = cs.t85_s, cs.rate700_K_s, cs.peak_C
    elif args.weld:
        eff = args.efficiency if args.efficiency is not None else ARC_EFFICIENCY[args.process]
        q = heat_input_kJ_mm(args.current, args.voltage, args.speed, eff)
        an = t85_en1011(q, args.thickness, args.preheat, args.joint)
        info["cooling"] = an.to_dict() | {"efficiency": eff, "process": args.process,
                                          "joint": args.joint, "source": "EN 1011-2 Annex D"}
        t85, rate, peak = an.t85_s, an.rate700_K_s, args.peak
        shape = args.shape or an.regime
    else:
        t85, rate, peak = args.t85, args.rate700, args.peak
    if args.model == "empirical":
        res = predict(comp, t85, rate, peak_C=peak, solidus_C=args.solidus)
    else:
        from .kinetics import rosenthal_curve, simulate_cycle
        if curve is None:
            curve = rosenthal_curve(t85, peak, args.preheat, shape)
            info["synthetic_cycle"] = {"shape": shape, "t85_s": t85, "peak_C": peak}
        res = simulate_cycle(comp, *curve, solidus_C=args.solidus, bs_model=args.bs_model)
    report = {"status": "DEMO - not validated", "model": args.model,
              "composition": comp.to_dict(), "ce_iiw": comp.ce_iiw, "pcm": comp.pcm} | info | {
        "result": res.to_dict(), "percent": res.percent()}
    if args.model == "kinetic":
        report["bs_model"] = args.bs_model
        report["cct_shape"] = shape
    return comp, res, report, curve


def format_text(comp, res, report):
    lines = [f"Material   : {comp.name}  (CE_IIW={comp.ce_iiw:.3f}, Pcm={comp.pcm:.3f})",
             f"Model      : {report['model']}" + (f" (Bs: {report['bs_model']})" if "bs_model" in report else "")]
    cr = res.critical
    lines.append(f"Suhu kritis: Ac1={cr['Ac1']:.0f}  Ac3={cr['Ac3']:.0f}  Bs={cr['Bs']:.0f}  Ms={cr['Ms']:.0f} °C")
    if "cooling" in report and "heat_input_kJ_mm" in report["cooling"]:
        c = report["cooling"]
        lines.append(f"Heat input : {c['heat_input_kJ_mm']:.3f} kJ/mm, aliran {c['regime']} "
                     f"(tebal transisi {c['transition_thickness_mm']:.1f} mm)")
    t85 = f"{res.t85_s:.2f} s" if res.t85_s else "-"
    rate = f"{res.rate700_K_s:.1f} K/s" if res.rate700_K_s else "-"
    if hasattr(res, "austenite_fraction"):
        lines.append(f"Zona       : {res.zone}  (Tpeak {res.peak_C:.0f} °C, austenit {100*res.austenite_fraction:.0f} %)")
        lines.append(f"t8/5       : {t85}   laju di 700 °C: {rate}   tM={res.tM_s:.2f} s  tB={res.tB_s:.1f} s")
    else:
        lines.append(f"Zona       : {res.zone}  (Tpeak {res.peak_C:.0f} °C, butir ASTM {res.grain_size_ASTM:g})")
        lines.append(f"t8/5       : {t85}   laju di 700 °C: {rate}")
        st = "  ".join(f"{k}={v:.0f}" for k, v in res.start_C.items() if v is not None)
        lines.append(f"Mulai (°C) : {st or '-'}")
    pc = res.percent()
    lines.append("Fasa (%)   : " + "  ".join(f"{k}={v}" for k, v in pc.items()))
    hv = [f"Maynier {res.hv_maynier:.0f}" if res.hv_maynier else None,
          f"Yurioka {res.hv_yurioka:.0f}" if getattr(res, "hv_yurioka", None) else None]
    lines.append("Kekerasan  : " + (", ".join(h for h in hv if h) or "-") + " HV")
    for w in res.warnings:
        lines.append(f"PERINGATAN : {w}")
    return "\n".join(lines)


def main(argv=None):
    args = build_parser().parse_args(argv)
    comp, res, report, curve = run(args)
    print(format_text(comp, res, report))
    if args.output:
        out = Path(args.output)
        out.mkdir(parents=True, exist_ok=True)
        (out / "report.json").write_text(json.dumps(report, indent=2))
        from . import plots
        if args.model == "empirical":
            plots.phase_vs_t85(comp, out / "phase_vs_t85.png", mark_t85=res.t85_s)
        if curve is not None:
            plots.cooling_curve(*curve, comp, out / "cooling_curve.png")
        if args.model == "kinetic":
            import numpy as np

            from .kinetics import cct_family
            pk = min(max(res.peak_C, 1000.0), 1400.0)
            mark = round(res.t85_s, 2) if res.t85_s else None
            t85s = sorted(set(CCT_T85) | ({mark} if mark else set()))
            m, curves = cct_family(comp, t85s, peak_C=pk, preheat_C=args.preheat,
                                   shape=report["cct_shape"], bs_model=args.bs_model)
            plots.cct_diagram(m, curves, out / "cct.png", peak_C=pk, mark_t85=mark)
            _, dense = cct_family(comp, list(np.geomspace(0.5, 300, 36)), peak_C=pk,
                                  preheat_C=args.preheat, shape=report["cct_shape"],
                                  bs_model=args.bs_model)
            plots.phase_vs_t85_kinetic(comp, dense, out / "phase_vs_t85.png", mark_t85=res.t85_s,
                                       peak_C=pk, shape=report["cct_shape"])
            G = res.grain_size_ASTM if res.grain_size_ASTM == res.grain_size_ASTM else 8.0
            plots.ttt_diagram(m, out / "ttt.png", grain_size=G)
        print(f"Output     : {out}")
    return 0
