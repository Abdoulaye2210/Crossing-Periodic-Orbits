"""Draws docs/orbits.png, the picture at the head of the README: Figure 8 of the paper, six proved periodic orbits of
Chua's circuit in the double scroll regime, from the Chebyshev coefficients in results/, over a simulated trajectory.

    python3 docs/orbits.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code" / "scripts"))
import make_figures


def save(fig, name):
    fig.savefig(ROOT / "docs" / "orbits.png", dpi=240)
    make_figures.plt.close(fig)


make_figures.save = save
make_figures.fig_dscroll()
