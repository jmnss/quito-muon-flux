"""scripts/bending_path_weights.py: weight with which the transport part (decay, energy loss) feels the deflection along
the curved path, relative to a straight path at Z - delta (audit 2026-12-09, R1-G1). c = ∫ F w ds / (F_max ∫ w ds),
F(s) = ∫_0^s ds'/p. Analytic values fixed before running: decay (w = 1/p) gives 1/2 for ANY p(s), because
∫ F dF = F_max²/2; uniform w with constant p gives 1/2 as well."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location(
    "bpw", Path(__file__).resolve().parents[1] / "scripts" / "bending_path_weights.py")
bpw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bpw)


@pytest.mark.parametrize("p_of_s", [lambda s: 1.0 + 0 * s, lambda s: 1.0 + 3.0 * s / s[-1], lambda s: np.exp(s / s[-1])])
def test_decay_weight_is_one_half_for_any_momentum_profile(p_of_s):
    s = np.linspace(0.0, 2.0e4, 20001)
    c_decay, _ = bpw.path_weights(s, p_of_s(s), np.ones_like(s))
    assert c_decay == pytest.approx(0.5, abs=1e-6)


def test_uniform_density_constant_momentum_gives_one_half():
    s = np.linspace(0.0, 1.0e4, 20001)
    assert bpw.path_weights(s, np.full_like(s, 2.0), np.ones_like(s))[1] == pytest.approx(0.5, abs=1e-6)


def test_density_concentrated_near_ground_gives_less_than_one_half():
    s = np.linspace(0.0, 1.0e4, 20001)
    assert bpw.path_weights(s, np.full_like(s, 2.0), np.exp(-s / 2.0e3))[1] < 0.5
