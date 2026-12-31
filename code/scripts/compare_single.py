"""Comparison of one Chebyshev series per smooth segment (the setting of Gameiro-Lessard-Ricaud) with the
decomposition into pieces, scaled and unscaled.  Each configuration runs in its own process so that the peak
memory can be measured.
Usage: python3 scripts/compare_single.py run NAME SETTING M     (one configuration, prints a JSON line)
       python3 scripts/compare_single.py sweep NAME [NAME ...]  (all settings, smallest successful m)"""
import sys, os, json, time, subprocess, resource, math
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
sys.path.insert(0, CODE); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import numpy as np

OUT = os.path.join(ROOT, 'compare')
NCAP = int(os.environ.get("NCAP", "2700"))
# names used in the files of compare/ for the spiral orbits, and their words
ALIAS = {"S2": "S01", "S4": "S0111", "S8a": "S01010111", "S16": "S0101111111011111"}
M_LIST = [16, 24, 32, 48, 64, 96, 128, 160, 192, 256, 320, 384, 448, 512]


def setup(name, setting):
    from pws.systems import filippov_glr, chua_spiral, chua_double_scroll
    from pws.orbits import integrate_orbit
    from orbit_list import ORBITS, FILIPPOV_SCALE, SPIRAL_SCALE, DSCROLL_SCALE
    (nm, sysname, u0, region0, T) = [o for o in ORBITS if o[0] == ALIAS.get(name, name)][0]
    scale = {"filippov": FILIPPOV_SCALE, "chua_spiral": SPIRAL_SCALE, "chua_double_scroll": DSCROLL_SCALE}[sysname]
    make = {"filippov": filippov_glr, "chua_spiral": chua_spiral, "chua_double_scroll": chua_double_scroll}[sysname]
    system = make(scale=(scale if setting.endswith("scaled") and not setting.endswith("unscaled") else None))
    d = [float(x) for x in system.scale]
    u0s = [u0[i] / d[i] for i in range(system.n)]
    segs = integrate_orbit(system, u0s, region0, T)
    return system, segs


def predicted_tail(system, segs, S_list, m, nu=2.0):
    """non-rigorous predictor of the tail term lam (nu + 1/nu) beta / (2m) of Z1 (linear part only)"""
    worst = 0.0
    for sg, S in zip(segs, S_list):
        f = system.fields[sg["region"]]
        beta = max(sum(abs(float(x)) for x in row) for row in f.B)
        lam = (sg["t1"] - sg["t0"]) / (2 * S)
        worst = max(worst, lam * (nu + 1 / nu) * beta / (2 * m))
    return worst


def run_one(name, setting, m):
    from pws.orbits import build_problem, resolution_indicator, initial_pieces, choose_m, solve_adaptive
    from pws.proof import prove_existence
    t0 = time.time()
    system, segs = setup(name, setting)
    if setting.startswith("single"):
        S_list = [1] * len(segs)
        prob, x0 = build_problem(system, segs, m, S_list=S_list)
        xb = prob.newton(x0)
    else:
        if m == 0:
            m, _, _ = choose_m(system, segs)
        prob, xb = solve_adaptive(system, segs, m)
    t_newton = time.time() - t0
    ind = float(np.max(resolution_indicator(prob, xb)))
    res = prove_existence(prob, xb, verbose=False)
    out = dict(name=name, setting=setting, m=prob.m, N=prob.N, P=prob.P, resolution=ind, success=bool(res["success"]),
               Y=res["Y"], Z0=res["Z0"], Z1=res["Z1"], Z1_tail=res["Z1_tail"], Z2=res["Z2"],
               r_min=res.get("r_min"), r_max=res.get("r_max"), t_newton=t_newton, t_proof=res["time"],
               maxrss_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0)
    print("JSON " + json.dumps(out), flush=True)


def call(name, setting, m, timeout=1500):
    try:
        p = subprocess.run([sys.executable, "-u", os.path.abspath(__file__), "run", name, setting, str(m)],
                           capture_output=True, text=True, timeout=timeout)
        for line in p.stdout.splitlines():
            if line.startswith("JSON "):
                return json.loads(line[5:])
        return dict(name=name, setting=setting, m=m, error=(p.stderr[-400:] if p.stderr else "no output"))
    except subprocess.TimeoutExpired:
        return dict(name=name, setting=setting, m=m, error="timeout")


def sweep(name):
    os.makedirs(OUT, exist_ok=True)
    fout = os.path.join(OUT, name + ".json")
    done = json.load(open(fout)) if os.path.exists(fout) else {}
    for setting in ("pieces_scaled", "pieces_unscaled", "single_scaled", "single_unscaled"):
        if setting in done:
            continue
        if setting in os.environ.get("SKIP_SETTINGS", "").split(","):
            done[setting] = dict(attempts=[], final=None, skipped_reason=os.environ.get("SKIP_REASON", "not run"))
            json.dump(done, open(fout, "w"), indent=1)
            continue
        rec = dict(attempts=[])
        if setting.startswith("pieces"):
            r = call(name, setting, 0); rec["attempts"].append(r); rec["final"] = r
        else:
            system, segs = setup(name, setting)
            M, n = len(segs), system.n
            final = None
            for m in M_LIST:
                N = M * n + M * n * m
                if N > NCAP:
                    rec["cap_reached_at_m"] = m; rec["N_at_cap"] = N
                    break
                pt = predicted_tail(system, segs, [1] * M, m)
                if pt > 0.9:
                    rec.setdefault("skipped", []).append(dict(m=m, predicted_tail=pt))
                    continue
                r = call(name, setting, m)
                rec["attempts"].append(r)
                if r.get("success") and "first_success" not in rec:
                    rec["first_success"] = r
                if r.get("success") and r.get("r_min", 1.0) <= 1e-12:
                    final = r
                    break
            rec["final"] = final
            # smallest m for which the predicted tail term is below 0.9, and the corresponding N
            mm = next((m for m in range(8, 5000, 8) if predicted_tail(system, segs, [1] * M, m) <= 0.9), None)
            rec["m_needed_by_tail"] = mm
            rec["N_needed_by_tail"] = (M * n + M * n * mm) if mm else None
        done[setting] = rec
        json.dump(done, open(fout, "w"), indent=1)
        f = rec.get("final") or {}
        print("%-4s %-16s final m=%s N=%s success=%s Z1=%s r=%s t=%.0fs mem=%.0fMB  (attempts %d, m needed by tail %s, N %s)" % (
            name, setting, f.get("m"), f.get("N"), f.get("success"), ("%.3f" % f["Z1"]) if f.get("Z1") is not None else None,
            ("%.1e" % f["r_min"]) if f.get("r_min") else None, (f.get("t_newton", 0) + f.get("t_proof", 0)),
            f.get("maxrss_MB", 0), len(rec["attempts"]), rec.get("m_needed_by_tail"), rec.get("N_needed_by_tail")), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run_one(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        for nm in sys.argv[2:]:
            sweep(nm)
