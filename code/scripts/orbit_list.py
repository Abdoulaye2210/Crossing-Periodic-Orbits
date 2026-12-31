"""Starting data (non-rigorous) of the orbits treated in the paper.
Each entry: name, system, starting point on a switching plane (original coordinates), region entered, approximate period.
For the Lorenz system with relay the third coordinate is shifted by -27 (see pws/systems.py)."""
import os
from fractions import Fraction as Fr

FILIPPOV_SCALE = [1, Fr(3, 10)]
SPIRAL_SCALE = [1, Fr(1, 2), 3]
DSCROLL_SCALE = [1, Fr(2, 5), 1]
LORENZ_SCALE = [Fr(1, 2), 1, 1]
SPIRAL_C = Fr(1728, 10000)      # separates the two monotone branches of the return map (Section 8.3)
# numerical parameters: one series per segment for the first three systems (truncation order chosen by the program),
# pieces of half-length at most 0.055 with truncation order 32 for the Lorenz system with relay
NUMERICS = {"filippov": {}, "chua_spiral": {}, "chua_double_scroll": {}, "lorenz_relay": dict(m=32, lam_max=0.055)}

ORBITS = [
    # planar Filippov system: start on {u2 = 1}, entering R1
    ("F1", "filippov", [2.3397260502, 1.0], 1, 5.1567275751),
    ("F2", "filippov", [18.6600272809, 1.0], 1, 5.7551975403),
    ("F3", "filippov", [134.7742821129, 1.0], 1, 5.9446878669),
]

def _add_from_candidates():
    import json, os
    base = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), 'data') + os.sep
    if not os.path.exists(base + 'candidates_k8.json'):
        return
    c8 = json.load(open(base + 'candidates_k8.json'))
    # Chua's circuit with the parameters of Gameiro, Lessard and Ricaud (spiral attractor), start on {u1 = 1}
    # entering R3: all periodic orbits of the one-dimensional model of the return map with at most 12 returns.
    # The name is S followed by the word: 0 for a crossing with u2 < SPIRAL_C and 1 for u2 > SPIRAL_C.
    for f in json.load(open(base + 'candidates_spiral_words.json')):
        ORBITS.append(("S" + f["word"], "chua_spiral", f["start"], 3, f["T"]))
    # one longer orbit, with 16 returns
    ORBITS.append(("S0101111111011111", "chua_spiral", [1.0, 0.03536136549157652, -0.7250463331146236], 3, 105.2873857705341))
    # double scroll
    ORBITS.append(("D0", "chua_double_scroll", [1.0, 0.8175294812, -0.3465824680], 3, 2.4830548042))
    ds = sorted(c8["chua_double_scroll"], key=lambda f: (len(f["itinerary"]), f["T"]))
    for i, f in enumerate(ds):
        ORBITS.append(("D%d" % (i + 1), "chua_double_scroll", f["start"], 3, f["T"]))

_add_from_candidates()


def _add_lorenz():
    import json, os
    f = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), 'data', 'candidates_lorenz.json')
    if os.path.exists(f):
        for o in json.load(open(f)):
            y, z = o["start"][1], o["start"][2]
            ORBITS.append((o["word"], "lorenz_relay", [0.0, y, z - 27.0], 2, o["T"]))

_add_lorenz()
