"""Figure: fraction of the north–south cutoff excess over the centred dipole recovered by IGRF-14 truncated at degree N.

Input: truncation.csv of scripts/otso_degree_truncation.py. One line per zenith (30, 45, 60°), reference palette
slots blue/orange/aqua as in fig_directional.py (validated there), distinct markers and direct labels.
Saved with provenance.save_fig as ``directional_degree_truncation``.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"


def fractions(rows, zenith):
    """Sorted [(N, fraction in %)] for one zenith."""
    out = [(int(r["degree"]), 100 * float(r["ns_fraction"])) for r in rows if float(r["zenith_deg"]) == zenith]
    return sorted(out)


def fig_truncation(rows, zeniths=(30.0, 45.0, 60.0)):
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    for z, colr, mk, ls in zip(zeniths, (BLUE, ORANGE, AQUA), ("o", "s", "^"), ("-", "--", ":")):
        pts = fractions(rows, z)
        x = list(range(len(pts)))  # categorical degree axis (1, 2, 3, 4, 6, 13)
        y = [p[1] for p in pts]
        ax.plot(x, y, ls=ls, marker=mk, color=colr, lw=2, ms=6, mec="white", mew=0.8, label=f"zenith {z:g}°")
    ax.set_xticks(x, [str(p[0]) for p in pts])
    for i, (n, f) in enumerate(pts):  # direct labels of the last zenith (curves nearly coincide)
        if n in (2, 3):
            ax.annotate(f"{f:.0f} %", (i, f), xytext=(8, -10), textcoords="offset points", fontsize=8, color=TEXT)
    ax.axhline(100, color=TEXT2, lw=0.8)
    ax.axhline(0, color=TEXT2, lw=0.8)
    ax.grid(axis="y", color=GRID, lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("maximum degree N of IGRF-14 (1 = centred dipole, 13 = full)", color=TEXT, fontsize=9)
    ax.set_ylabel("N–S excess recovered (%)", color=TEXT, fontsize=9)
    ax.set_title("ΔR_NS(N) − ΔR_NS(dipole), as % of the full-field value (OTSO)", fontsize=9, color=TEXT, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    return fig


def main(argv=None):
    from provenance import save_fig
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", required=True, help="otso_degree_truncation.py run dir")
    args = ap.parse_args(argv)
    path = Path(args.run) / "truncation.csv"
    rows = list(csv.DictReader(open(path)))
    print(save_fig(fig_truncation(rows), "directional_degree_truncation", Path(args.run).name, [str(path)])[0])


if __name__ == "__main__":
    main()
