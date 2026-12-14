"""Loader for the BESS vertical muon tables in refs_pending/ (comment lines start with '#')."""
import csv
from pathlib import Path

import numpy as np


def load_bess(path):
    """Return a dict of numpy arrays: p_lo, p_hi [GeV/c], flux_mup/mum [(m2 sr s GeV/c)^-1], stat/sys errors,
    flux_tot = mu+ + mu-, err_tot = quadrature sum of all four errors."""
    lines = [l for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith("#")]
    rows = list(csv.DictReader(lines))
    out = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    out["p_lo"], out["p_hi"] = out.pop("p_lo_GeVc"), out.pop("p_hi_GeVc")
    out["flux_tot"] = out["flux_mup"] + out["flux_mum"]
    out["err_tot"] = np.sqrt(out["stat_mup"] ** 2 + out["sys_mup"] ** 2 + out["stat_mum"] ** 2 + out["sys_mum"] ** 2)
    return out
