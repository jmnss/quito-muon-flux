"""flux_directions.py: --interaction/--primary build the FluxModel; defaults are the baseline (NOTES.md D4, D5)."""
import argparse
import importlib.util
from pathlib import Path

from flux.mceq_flux import FluxModel

_spec = importlib.util.spec_from_file_location(
    "flux_directions", Path(__file__).resolve().parents[1] / "scripts" / "flux_directions.py")
fd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fd)


def test_default_model_is_baseline():
    args = argparse.Namespace(interaction=FluxModel.interaction_model, primary=FluxModel.primary)
    assert fd.model_from_args(args) == FluxModel()


def test_model_options_propagate():
    m = fd.model_from_args(argparse.Namespace(interaction="EPOSLHC", primary="H3a"))
    assert m.interaction_model == "EPOSLHC" and m.primary == "H3a"
    assert m.density == FluxModel().density and m.time_interval is None
