"""phasetrans: weld HAZ phase-fraction prediction (stage 1 empirical + stage 2 kinetic, DEMO)."""
from .composition import DH36_TYPICAL, Composition
from .cooling import heat_input_kJ_mm, summarize_cycle, t85_en1011
from .critical import critical_temperatures
from .kinetics import KineticTracker, LiModel, cct_family, rosenthal_curve, simulate_cycle
from .tracker import ThermalTracker
from .transform import PhaseResult, predict

__all__ = ["Composition", "DH36_TYPICAL", "critical_temperatures", "heat_input_kJ_mm",
           "summarize_cycle", "t85_en1011", "predict", "PhaseResult", "ThermalTracker",
           "LiModel", "KineticTracker", "simulate_cycle", "cct_family", "rosenthal_curve"]
__version__ = "0.2.0"
