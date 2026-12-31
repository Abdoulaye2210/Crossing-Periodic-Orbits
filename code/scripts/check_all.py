"""One command for all the checks of the paper:   python3 scripts/check_all.py

1. verify.py recomputes, from the stored data results/*.json alone, the bounds of Theorem 4.2, a radius with
   p(r) < 0, the itinerary certificate of Theorem 5.3, the period and the multipliers of Theorems 6.3 to 6.5, and the
   words of the orbits of the Lorenz system with a relay (output in verified/).
2. sliding.py verify does the same for the sliding orbit Gamma_0; exact_check.py verifies the four orbits of the
   Filippov system in exact integer arithmetic; false_chain.py proves the zero of F of Remark 5.5.
3. symmetry.py decides which orbits are symmetric; continuation.py same proves the first interval of each branch of
   Theorem 1.2 and shows that it contains the orbit of Theorem 1.1; distinct.py makes the comparisons of itineraries, periods and
   switching points used in the proofs of Theorems 1.1 to 1.4; extras_run.py encloses the multipliers by Theorem 6.5;
   closed_form_check.py is the second proof for the orbits of Chua's circuit (output in verified_extra/).
4. make_tables.py rebuilds the tables and the numbers of the paper in a temporary directory, and the result is
   compared with the files in tables/ (computing times are not compared).
The exit code is 0 if and only if every proof succeeds and every table agrees with the paper.

Not included, because they take longer: the branches of Theorem 1.2,
    python3 scripts/continuation.py G0 G1 G2 G3                 (about half an hour)
the comparison of Appendix B, after deleting compare/*.json,
    python3 scripts/compare_single.py sweep F1 F2 F3 S1 S2 S4 S8a S16 D1 D3 D7 D16     (about an hour, 2 GB)
and the numerical estimates of Appendix D, python3 scripts/exponents.py."""
import os, sys, subprocess, tempfile, time, re, json
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); ROOT = os.path.dirname(CODE)
TIMED = {"TotVerif", "TotBranch", "CheckMinutes", "MaxCertTime"}


def run(args, env=None):
    print("$ python3 " + " ".join(args), flush=True)
    r = subprocess.run([sys.executable] + args, cwd=HERE, env=env)
    if r.returncode:
        print("FAILED:", " ".join(args)); sys.exit(1)


def macros(path):
    return dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", open(path).read()))


NUM = re.compile(r"(-?[0-9.]+)\\cdot ?10\^\{(-?[0-9]+)\}")


def close(x, y, any_size=False):
    """equal cells; bounds of the size of the rounding errors (below 10^-8), which depend on the numerical inverse A_m and hence
    on the linear algebra library, are compared up to a factor of ten.  With any_size this holds for all numbers with a power of
    ten: the relative radii of Table 8 come from such bounds, multiplied by large condition numbers"""
    if x == y:
        return True
    p, q = NUM.fullmatch(x.strip(" $\\\n")), NUM.fullmatch(y.strip(" $\\\n"))
    if not (p and q and (any_size or (int(p.group(2)) <= -8 and int(q.group(2)) <= -8))):
        return False
    r = float(p.group(1)) * 10.0 ** int(p.group(2)) / (float(q.group(1)) * 10.0 ** int(q.group(2)))
    return 0.1 <= r <= 10


def same(a, b, name):
    A, B = [l.split("&") for l in open(a)], [l.split("&") for l in open(b)]
    if name == "tab_closed.tex":                       # the last two columns are computing times
        A, B = [l[:-2] for l in A], [l[:-2] for l in B]
    if name == "tab_branches.tex":                     # the last column is a computing time
        A, B = [l[:-1] for l in A], [l[:-1] for l in B]
    return len(A) == len(B) and all(len(x) == len(y) and all(close(u, v, name == "tab_general_mult.tex") for u, v in zip(x, y)) for x, y in zip(A, B))


if __name__ == "__main__":
    t0 = time.time()
    run(["verify.py", "F", "S", "D", "L", "--force"])
    for f in sorted(os.listdir(os.path.join(ROOT, "verified"))):
        v = json.load(open(os.path.join(ROOT, "verified", f)))
        if not (v["success"] and v["itinerary_ok"] and v["minimal_period"] and v["stability"] in ("stable", "unstable", "saddle")):
            print("proof failed:", f); sys.exit(1)
    run(["sliding.py", "verify"])
    run(["exact_check.py"])
    run(["false_chain.py"])
    run(["symmetry.py"])
    run(["continuation.py", "same", "G0", "G1", "G2", "G3"])
    run(["distinct.py"])
    run(["extras_run.py", "F", "S", "D"])
    run(["extras_run.py", "D10", "D13", "D14"], env=dict(os.environ, CERTIFICATES="results_pieces"))
    run(["closed_form_check.py"])
    tmp = tempfile.mkdtemp()
    run(["make_tables.py"], env=dict(os.environ, TEX_OUT=tmp))
    bad = []
    for f in sorted(os.listdir(tmp)):
        ref = os.path.join(ROOT, "tables", f)
        if f == "numbers.tex":
            a, b = macros(os.path.join(tmp, f)), macros(ref)
            bad += ["numbers.tex: \\" + k for k in a if k not in TIMED and a[k] != b.get(k)]
        elif not os.path.exists(ref) or not same(os.path.join(tmp, f), ref, f):
            bad.append(f)
    dt = time.time() - t0
    os.makedirs(os.path.join(ROOT, "logs"), exist_ok=True)
    open(os.path.join(ROOT, "logs", "check_all_time.txt"), "w").write("%.0f" % dt)
    if bad:
        print("tables that differ from the paper:", bad); sys.exit(1)
    print("all %d tables agree with the paper; total time %.0f s" % (len(os.listdir(tmp)), dt))
