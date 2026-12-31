"""Run the computer-assisted proofs.  Usage: run_all.py NAME [NAME ...]   (or a prefix such as F, S, D, L)"""
import json, time
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from pws.systems import filippov_glr, chua_spiral, chua_double_scroll, lorenz_relay
from pws.pipeline import run_orbit
from orbit_list import ORBITS, FILIPPOV_SCALE, SPIRAL_SCALE, DSCROLL_SCALE, LORENZ_SCALE, NUMERICS

SYS = {"filippov": lambda: filippov_glr(scale=FILIPPOV_SCALE),
       "chua_spiral": lambda: chua_spiral(scale=SPIRAL_SCALE),
       "chua_double_scroll": lambda: chua_double_scroll(scale=DSCROLL_SCALE),
       "lorenz_relay": lambda: lorenz_relay(scale=LORENZ_SCALE)}
RES = os.path.join(ROOT, 'results') + os.sep

def main(args):
    for (name, sysname, u0, region0, T) in ORBITS:
        if not any(name == a or (len(a) == 1 and name.startswith(a)) for a in args):
            continue
        if os.path.exists(RES + name + '.json') and '--force' not in args:
            print(name, "already done"); continue
        S = SYS[sysname]()
        out, prob, xb = run_orbit(S, name, u0, region0, T, **NUMERICS[sysname])
        out["start"] = list(u0); out["region0"] = region0; out["T_guess"] = T
        json.dump(out, open(RES + name + '.json', 'w'), indent=1)

if __name__ == "__main__":
    main(sys.argv[1:])
