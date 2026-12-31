"""LaTeX tables and number macros of the paper, generated from results/*.json (data of the proofs) and
verified/*.json (output of the independent verification).  The two sets of files are compared first."""
import os, sys, json, math, re
from fractions import Fraction as Fr
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_CEILING, ROUND_FLOOR
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
RES = os.path.join(ROOT, 'results'); VER = os.path.join(ROOT, 'verified'); TEX = os.environ.get('TEX_OUT', os.path.join(ROOT, 'tables'))

EXT = os.path.join(ROOT, 'verified_extra')
sys.path.insert(0, HERE)
from orbit_list import ORBITS
ORDER = [o[0] for o in ORBITS]


def sci(x, digits=2, up=True):
    """x > 0 as  a.bc x 10^e, rounded up (upper bounds) or down (lower bounds)"""
    if x == 0:
        return "0"
    d = Decimal(x)
    e = d.adjusted()
    q = (d / (Decimal(10) ** e)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_CEILING if up else ROUND_FLOOR)
    if q >= 10:
        q = (q / 10).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_CEILING if up else ROUND_FLOOR); e += 1
    return r"%s\cdot 10^{%d}" % (q, e)


def near(x, digits=1):
    """x > 0 as  a.b x 10^e, rounded to the nearest"""
    a, e = ("%.*e" % (digits, x)).split("e"); return r"%s\cdot 10^{%d}" % (a, int(e))


def plain_up(x, decimals=3):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_CEILING))


def encl(c, e, extra=0):
    """the interval [c - e, c + e] (doubles) as  'decimal \\pm bound'  with a correctly inflated bound"""
    if e == 0:
        return str(Decimal(c))
    dec = max(0, -Decimal(e).adjusted() + extra)
    pc = Decimal(c).quantize(Decimal(1).scaleb(-dec), rounding=ROUND_HALF_EVEN)
    ee = Decimal(e) + abs(Decimal(c) - pc)
    return r"%s \pm %s" % (pc, sci(ee, 1, True))


def arbstr(s):
    """'[m +/- r]' printed by Arb (a rigorous decimal enclosure)  ->  LaTeX"""
    mm = re.match(r"\[(\S+) \+/- (\S+)\]", s)
    mid, rad = mm.group(1), mm.group(2)

    def tex(v):
        if "e" in v:
            a, b = v.split("e")
            return r"%s\cdot 10^{%d}" % (a, int(b))
        return v
    return r"%s \pm %s" % (tex(mid), tex(rad))


def word(itin):
    """itinerary as a cyclic word in the blocks a = 32 and b = 12, run-length encoded"""
    blocks = [itin[i:i + 2] for i in range(0, len(itin), 2)]
    if not all(b in ("32", "12") for b in blocks):
        return itin
    w = "".join("a" if b == "32" else "b" for b in blocks)
    if len(set(w)) == 1:
        return "%s^{%d}" % (w[0], len(w)) if len(w) > 1 else w[0]
    # rotate so that the word starts at the beginning of a run of a's and ends with b
    L = len(w)
    best = None
    for s in range(L):
        v = w[s:] + w[:s]
        if v[0] == "a" and v[-1] == "b":
            runs = [(mm.group(0)[0], len(mm.group(0))) for mm in re.finditer(r"a+|b+", v)]
            key = [(-n if c == "a" else n) for c, n in runs]
            if best is None or key < best[0]:
                best = (key, runs)
    runs = best[1]
    # detect a repetition of a shorter pattern
    R = len(runs)
    for per in range(2, R, 2):
        if R % per == 0 and runs == runs[:per] * (R // per):
            inner = "".join(c if n == 1 else "%s^{%d}" % (c, n) for c, n in runs[:per])
            return "(%s)^{%d}" % (inner, R // per)
    return "".join(c if n == 1 else "%s^{%d}" % (c, n) for c, n in runs)


def digits(c, e, nmax=10):
    """decimal with at most nmax significant digits whose distance to every point of [c-e, c+e] is less than one
    unit of its last digit"""
    d = Decimal(c); e = Decimal(e); a = d.adjusted()
    for n in range(nmax, 0, -1):
        u = Decimal(1).scaleb(a - n + 1); q = d.quantize(u, rounding=ROUND_HALF_EVEN)
        if e + abs(d - q) < u:
            return q, a
    raise ValueError("no correct digit: %r +/- %r" % (c, e))


def dec(p, nmax=10):
    q, a = digits(p[0], p[1], nmax); return format(q, "f")


def scid(p, nmax=6):
    q, a = digits(p[0], p[1], nmax); m = q.scaleb(-a)
    return r"%s\cdot 10^{%d}" % (format(m, "f"), a)


def swap_invariant(itin):
    sw = itin.translate(str.maketrans("13", "31"))
    return any(sw == itin[s:] + itin[:s] for s in range(len(itin)))


def load(*p):
    return json.load(open(os.path.join(ROOT, *p)))


def write(name, lines):
    open(os.path.join(TEX, name), "w").write("\n".join(lines) + "\n")


def compare_tables():
    """tables of Appendix B (compare/*.json); the spiral orbits are given by their words"""
    WORDS = {"S1": "1", "S2": "01", "S4": "0111", "S8a": "01010111", "S16": "0101111111011111"}
    LAB = lambda nm: r"$\Gamma_{%s}$" % nm[1:] if nm[0] == "F" else (r"$\mathtt{%s}$" % WORDS[nm] if nm in WORDS else r"$\Do_{%s}$" % nm[1:])
    # ---- comparison with one series per segment (compare/*.json): two tables
    rows_a, rows_b = [], []
    CMP = ["F1", "F2", "F3", "S1", "S2", "S4", "S8a", "S16", "D1", "D3", "D7", "D16"]
    SETS = ["pieces_scaled", "single_scaled", "single_unscaled", "pieces_unscaled"]
    for nm in CMP:
        fc = os.path.join(ROOT, "compare", nm + ".json")
        if not os.path.exists(fc):
            continue
        cd = json.load(open(fc))
        nseg = {"F1": 2, "F2": 2, "F3": 2, "S1": 2, "S2": 4, "S4": 8, "S8a": 16, "S16": 32, "D1": 2, "D3": 6, "D7": 16, "D16": 24}[nm]
        fin = {st: (cd.get(st, {}).get("final") or None) for st in SETS}
        for st in SETS:
            f = fin[st]
            assert f is None or (f["success"] and f["r_min"] <= 1e-12), (nm, st)
        n_ = 3 if nm[0] != "F" else 2
        def cells_a(f, st):
            if f is None:
                return ["--", "--", "--"] if st.startswith("pieces") else ["--", "--"]
            P = (f["N"] - nseg * n_) // (n_ * f["m"])
            if st.startswith("pieces"):
                return ["%d" % f["m"], "%d" % P, "%d" % f["N"]]
            assert P == nseg
            return ["%d" % f["m"], "%d" % f["N"]]
        ca = [LAB(nm), "%d" % nseg]
        for st in SETS:
            ca += cells_a(fin[st], st)
        rows_a.append(" & ".join(ca) + r" \\")
        cb = [LAB(nm)]
        for st in SETS:
            f = fin[st]
            if f is None:
                cb += ["--", "--", "--"]
            else:
                t = f["t_newton"] + f["t_proof"]
                cb += ["%.2f" % f["Z1"], "$%s$" % sci(f["r_min"], 0), ("%.1f" % t) if t < 10 else ("%.0f" % t)]
        rows_b.append(" & ".join(cb) + r" \\")
    open(os.path.join(TEX, "tab_compare_a.tex"), "w").write("\n".join(rows_a) + "\n")
    open(os.path.join(TEX, "tab_compare_b.tex"), "w").write("\n".join(rows_b) + "\n")


def closed_table(R, fam):
    """Appendix C: the second proof by the closed form of the flow"""
    cf = load("verified_extra", "closed_form.json"); rows = []
    for f, lab in (("S", "spiral regime"), ("D", "double scroll regime")):
        z = [cf[n] for n in fam[f]]; assert all(x["agree"] for x in z)
        rows.append(r"%s & $%d$ & $%d$ & $%d$ & $%d$ & $%s$ & $%d$ & $%.1f$ & $%.0f$\\" % (lab, len(z), sum(x["prec"] == 128 for x in z), sum(x["prec"] == 192 for x in z), sum(x["prec"] == 256 for x in z),
                    sci(max(x["r"] for x in z), 1), max(x["boxes"] for x in z), sum(x["time"] for x in z), sum(x["time_chebyshev"] for x in z)))
    write("tab_closed.tex", rows)


def main():
    R = {n: load("results", n + ".json") for n in ORDER}; V = {n: load("verified", n + ".json") for n in ORDER}
    fam = {f: [n for n in ORDER if R[n]["system"] == s] for f, s in (("F", "filippov"), ("S", "chua_spiral"), ("D", "chua_double_scroll"), ("L", "lorenz_relay"))}
    # ---- consistency between the proofs and the separate verification
    for nm in ORDER:
        r, v = R[nm], V[nm]
        assert r["success"] and v["success"] and v["itinerary_ok"] and v["minimal_period"] and r["itinerary_ok"] and r["minimal_period"], nm
        assert r["N"] == v["N"] and r["stability"] == v["stability"], nm
        for k in ("Z1", "Z2", "Z3"):
            assert abs(r[k] - v[k]) <= 1e-3 * abs(v[k]) + 1e-290, (nm, k, r[k], v[k])
        assert 0.4 < r["r_min"] / v["r_min"] < 2.5 and abs(r["period"] - v["period"]) <= v["period_rad"], nm
    G0 = load("results", "G0.json"); G0v = load("verified_extra", "G0.json"); assert abs(G0["period"][0] - G0v["period"][0]) <= G0v["period"][1]
    per = lambda n: (V[n]["period"], V[n]["period_rad"])
    # ---- Filippov
    write("tab_F_main.tex", [r"$%d$ & $%s$ & $%s$ & $%s$ & $%s$\\" % (i + 1, dec(V[n]["switching_points"][0][0], 11), dec(V[n]["switching_points"][1][0], 11), dec(per(n), 11), dec(V[n]["multiplier"], 10)) for i, n in enumerate(fam["F"])])
    rows = [r"$\Gamma_0$ & $%d$ & $%d$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\" % (G0["m"], G0["N"], sci(G0v["Y"], 1), sci(G0v["Z0"], 1), plain_up(G0v["Z1"]), sci(G0v["Z2"], 1), sci(G0v["Z3"], 1), sci(G0v["r_min"], 1), sci(G0v["r_max"], 1, False), "+".join(str(b) for b in G0v["boxes"]))]
    for i, n in enumerate(fam["F"]):
        v = V[n]; bx = [a["boxes"] for a in ()] or R[n]["itinerary_nsub"]
        rows.append(r"$\Gamma_%d$ & $%d$ & $%d$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\" % (i + 1, R[n]["m"], R[n]["N"], sci(v["Y"], 1), sci(v["Z0"], 1), plain_up(v["Z1"]), sci(v["Z2"], 1), sci(v["Z3"], 1), sci(v["r_min"], 1), sci(v["r_max"], 1, False), "+".join(str(b) for b in bx)))
    write("tab_F_proof.tex", rows)
    rows = [r"$\Gamma_0$ & $\theta^-$ & $%s$\\" % encl(*G0v["q1"]), r" & landing point & $%s$\\" % encl(*G0v["landing"]), r" & $\tau$ & $%s$\\" % encl(*G0v["period"]), r"\addlinespace"]
    for i, n in enumerate(fam["F"]):
        v = V[n]
        rows += [r"$\Gamma_%d$ & $\theta^+$ & $%s$\\" % (i + 1, encl(*v["switching_points"][0][0])), r" & $\theta^-$ & $%s$\\" % encl(*v["switching_points"][1][0]),
                 r" & $\tau$ & $%s$\\" % encl(*per(n)), r" & $\mu$ & $%s$\\" % encl(*v["multiplier"])] + ([r"\addlinespace"] if i < 2 else [])
    write("tab_F_orbits.tex", rows)
    # ---- branches in beta
    rows = []; tb = 0
    for i in range(4):
        b = load("verified_extra", "branch_G%d.json" % i); assert b["contiguous"] and Fr(b["beta_min"]) == Fr(79, 100) and Fr(b["beta_max"]) == Fr(84, 100); tb += b["time"]
        q0, q1 = b["q0"], b["q1"]
        lo = lambda x: Decimal(x).quantize(Decimal("0.01"), rounding=ROUND_FLOOR); hi = lambda x: Decimal(x).quantize(Decimal("0.01"), rounding=ROUND_CEILING)
        mu = r"[%s,\,%s]" % (Decimal(b["mu_min"]).quantize(Decimal("0.001"), rounding=ROUND_FLOOR), Decimal(b["mu_max"]).quantize(Decimal("0.001"), rounding=ROUND_CEILING)) if i else None
        rows.append(r"$\Gamma_%d$ & $%d$ & $%d$ & $%s$ & $%s$ & $[%s,\,%s]$ & $[%s,\,%s]$ & %s & $%d$\\" % (i, b["m"], b["intervals"], near(2 * b["h_min"]), near(2 * b["h_max"]), lo(q1[0]), hi(q1[1]), lo(q0[0]), hi(q0[1]), "$%s$" % mu if mu else "", round(b["time"])))
    write("tab_branches.tex", rows)
    # ---- Chua, spiral regime
    wd = lambda n: n[1:]
    write("tab_S_orbits.tex", [r"$\mathtt{%s}$ & $%d$ & $%s$ & $%s$ & $%s$\\" % (wd(n), len(R[n]["segs"]) // 2, dec(per(n)), dec(V[n]["mu1"]), scid(V[n]["mu2"])) for n in fam["S"]])
    pr = lambda lab, n: r"%s & $%d$ & $%d$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%d$\\" % (lab, R[n]["m"], R[n]["N"], sci(V[n]["Y"], 1), sci(V[n]["Z0"], 1), plain_up(V[n]["Z1"]), sci(V[n]["Z2"], 1), sci(V[n]["r_min"], 1), sci(V[n]["r_max"], 1, False), V[n]["boxes"])
    write("tab_S_proof.tex", [pr(r"$\mathtt{%s}$" % wd(n), n) for n in fam["S"]])
    # ---- Chua, double scroll regime
    sym = load("verified_extra", "symmetry.json"); st = {n: sym[n]["status"] == "symmetric" for n in sym}
    write("tab_D_orbits.tex", [r"$\Do_{%s}%s$ & $%s$ & $%s$ & $%s$ & $%s$\\" % (n[1:], "^*" if st[n] else "", word(R[n]["itinerary"]), dec(per(n)), dec(V[n]["mu1"]), scid(V[n]["mu2"])) for n in fam["D"]])
    write("tab_D_proof.tex", [pr(r"$\Do_{%s}$" % n[1:], n) for n in fam["D"]])
    # ---- Lorenz with relay
    write("tab_L_orbits.tex", [r"$\mathtt{%s}%s$ & $%d$ & $%s$ & $%s$ & $%s$ & $%d$ & $%d$ & $%s$ & $%s$\\" % (n, "^*" if st[n] else "", len(R[n]["segs"]), dec(per(n)), dec(V[n]["mu1"]), scid(V[n]["mu2"]), R[n]["pieces"], R[n]["N"], plain_up(V[n]["Z1"]), sci(V[n]["r_min"], 1)) for n in fam["L"]])
    # ---- multipliers by the general theorem
    rel = lambda p: float(p[1]) / abs(p[0])
    cells = []
    for n in fam["F"] + fam["S"] + fam["D"]:
        e = load("verified_extra", n + ".json"); mark = ""
        if n in fam["D"] and ("mu1_general" not in e or abs(e["mu1_general"][0]) <= e["mu1_general"][1]):
            e = load("verified_extra", "pieces_" + n + ".json"); mark = r"\dagger"      # certificate with several pieces per segment
        g = e["mu_general"] if n in fam["F"] else e["mu1_general"]; x = V[n]["multiplier"] if n in fam["F"] else V[n]["mu1"]
        assert abs(g[0] - x[0]) <= g[1] + x[1], n
        lab = r"$\Gamma_%s$" % n[1:] if n in fam["F"] else (r"$\mathtt{%s}$" % wd(n) if n in fam["S"] else r"$\Do_{%s}%s$" % (n[1:], "^" + mark if mark else ""))
        cells.append("%s & $%s$ & $%s$" % (lab, sci(rel(g), 0), sci(rel(x), 0)))
    h = math.ceil(len(cells) / 3); write("tab_general_mult.tex", [" & ".join(cells[i + c * h] if i + c * h < len(cells) else " & & " for c in range(3)) + r"\\" for i in range(h)])
    # ---- second proof by the closed form
    closed_table(R, fam); compare_tables()
    # ---- periodic orbit sums
    ex = load("verified_extra", "exponents.json")
    write("tab_sums.tex", [r"$%d$ & $%d$ & $%d$ & $%.3f$ & $%.4f$ & $%.4f$\\" % (z["k"], z["orbits"], z["N"], z["Gamma"], z["lam"], z["equal"] / ex["spiral"]["Tbar"]) for z in ex["spiral_sums"]])
    # ---- numbers used in the text
    times = [V[n]["time"] for n in ORDER]; pt = [R[n]["time"] for n in ORDER]
    mac = {"Norbits": len(ORDER) + 1, "NorbS": len(fam["S"]), "NorbD": len(fam["D"]), "NorbL": len(fam["L"]),
           "NtotS": 2 * len(fam["S"]), "NtotD": 2 * len(fam["D"]) - sum(st[n] for n in fam["D"]), "NtotL": 2 * len(fam["L"]) - sum(st[n] for n in fam["L"]),
           "MaxN": max(R[n]["N"] for n in ORDER), "MaxProof": math.ceil(max(pt)), "TotProof": round(sum(pt) + G0["time"]), "TotVerif": round(sum(times)),
           "TotBranch": round(tb / 60), "MaxBoxes": max(V[n]["boxes"] for n in ORDER), "MaxMuD": "2.6\\cdot10^5",
           "LamS": "%.4f" % ex["spiral"]["lyap"][0], "LamSerr": "%.4f" % ex["spiral"]["err"][0], "LamD": "%.4f" % ex["dscroll"]["lyap"][0], "LamDerr": "%.4f" % ex["dscroll"]["err"][0],
           "TbarS": "%.3f" % ex["spiral"]["Tbar"], "MaxCertTime": "%.1f" % (math.ceil(10 * max(V[n]["time_itinerary"] for n in ORDER)) / 10),
           "CheckMinutes": check_minutes()}
    write("numbers.tex", [r"\newcommand{\%s}{%s}" % (k, v) for k, v in mac.items()])
    print(mac)


def check_minutes():
    f = os.path.join(ROOT, "logs", "check_all_time.txt")
    return str(round(float(open(f).read()) / 60)) if os.path.exists(f) else "?"


if __name__ == "__main__":
    main()
