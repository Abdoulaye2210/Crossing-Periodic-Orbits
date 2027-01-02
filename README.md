# Crossing periodic orbits of piecewise-smooth systems: programs and data

Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA

This repository belongs to the paper

> A. Thiam, *Computer-assisted proofs with certified itineraries and Floquet multipliers for crossing periodic orbits of
> piecewise-smooth systems*, preprint, 2027.

It contains everything needed to check the computer-assisted proofs of the paper again, with one command.

The programs and data of the companion paper

> A. Thiam, *Computer-assisted proofs and search with linear and learned return maps for unstable periodic orbits of
> chaotic recurrent networks*, preprint, 2027

are in the repository [Periodic-Orbits-Recurrent-Networks](https://github.com/Abdoulaye2210/Periodic-Orbits-Recurrent-Networks).

<p align="center"><img src="docs/orbits.png" width="680" alt="Six of the proved periodic orbits of Chua's circuit"></p>

*Six of the seventeen proved periodic orbits of Chua's circuit in the double scroll regime, those of Figure 8 of the paper, over a simulated
trajectory. The program `docs/orbits.py` draws this picture from the files in `results/`.*

## The paper

**Abstract.** We give computer-assisted proofs of the existence of crossing periodic orbits of piecewise-smooth systems with polynomial vector fields, and
we determine the regions they visit, their minimal periods and their Floquet multipliers. Existence follows from a Newton-Kantorovich
argument on Chebyshev coefficients with explicit estimates. This argument gives only a closed chain of arcs, and we show by an example that
such a chain need not be an orbit. A second step, in interval arithmetic, therefore certifies that every arc stays in its region and crosses
the switching set transversally. The multipliers are enclosed by explicit formulas in the plane and for continuous piecewise-linear systems,
and in any dimension from the derivative already used in the existence proof. The method needs neither a closed form of the flow nor a
rigorous integrator. We show that a planar Filippov system has four nested periodic orbits, three of them proved for the first time and one
with a sliding segment, and we follow them over an interval of parameters together with their stability types. A separate program confirms
the existence of the four orbits in exact integer arithmetic, without any rounding. For Chua's circuit we obtain forty-five saddle orbits,
or eighty-eight with their mirror images, with up to thirty-two crossings per period; in the spiral regime they include every orbit with at
most twelve turns that a one-dimensional model of the return map predicts. For two of them an earlier proof of this kind used 210 and 410
coefficients per arc, and ours needs only 24. A second proof with the closed form of the flow gives the same periods and multipliers, within
the error bounds, for all forty-five orbits. For the Lorenz system with a relay, which is nonlinear and discontinuous in dimension three, we
obtain a periodic orbit for every symbolic sequence of length two to six. Each orbit is given by explicit series with an error below
10<sup>−12</sup>, and all the proofs can be checked again from stored data. The companion paper uses the certificate for chaotic recurrent
neural networks and proves the existence of hundreds of unstable periodic orbits, in networks with up to ninety-six units.

| | |
|---|---|
| Author | Abdoulaye Thiam |
| Length | 76 pages, 10 figures, 14 tables |
| Keywords | Piecewise-smooth systems, Filippov systems, Chua's circuit, periodic orbits, computer-assisted proofs, Chebyshev series, Floquet multipliers |
| Subjects | Dynamical Systems (math.DS); Numerical Analysis (math.NA); Chaotic Dynamics (nlin.CD) |
| MSC 2020 | 37C27, 65G40 (primary); 34A36, 37M21, 65L60, 94C05 (secondary) |
| License | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

## What is proved

| System | Orbits | In the paper | Files |
|---|---|---|---|
| Planar Filippov system | 4 nested orbits, one of them with a sliding segment | Theorem&nbsp;1.1 | `results/F1.json`, `F2.json`, `F3.json`, `G0.json` |
| The same system for all $`\beta \in [0.79, 0.84]`$ | 4 branches of orbits | Theorem&nbsp;1.2 | `verified_extra/branch_G0.json` to `branch_G3.json` |
| Chua's circuit, spiral regime | 28 orbits | Theorem&nbsp;1.3 | `results/S1.json` and the other files S followed by the word |
| Chua's circuit, double scroll regime | 17 orbits | Theorem&nbsp;1.3 | `results/D0.json` to `D16.json` |
| Lorenz system with a relay | 12 orbits, or 21 with their mirror images | Theorem&nbsp;1.4 | `results/LR.json`, `LLR.json` and so on, named by their words |

## Contents

1. `figures/` the ten figures of the paper as PDF and PNG files. [This page](figures/README.md) shows all of them.
2. `tables/` the tables of the paper. [This page](tables/README.md) shows all of them, and `tables/csv/` contains each of them as a CSV file.
   The LaTeX files `tab_*.tex` and `numbers.tex` are written by `make_tables.py`, and `printed_tables.tex`
   contains the tables as they are printed in the paper (a few of them in another arrangement, with the same numbers).
3. `code/pws/` the library.
   1. `systems.py` the systems in exact rational arithmetic (Filippov system, Chua's circuit in the spiral and in the
      double scroll regime, Lorenz system with a relay) and the diagonal scaling.
   2. `core.py` the map F of Section 3, its derivative and Newton's method; open chains of Section 3.4.
   3. `orbits.py` numerical integration, choice of the truncation order and of the number of pieces.
   4. `proof.py` the bounds Y, Z0, Z1, Z2, Z3 of Theorem 4.2 and the radii polynomial, in ball arithmetic.
   5. `certify.py` the itinerary certificate (Theorem 5.3, with Lemma 5.6 for the arc that starts at the fold point), the count
      of the maxima (Lemma 5.7), the multipliers of Theorems 6.3 and 6.4.
   6. `closedform.py` the second proof for the orbits of Chua's circuit with matrix exponentials (Appendix C: Proposition C.1 and Lemma C.2).
   7. `pipeline.py` one orbit from start to end.
   8. `pwlflow.py` a fast floating point flow of the Chua systems, used only for the search.
   9. `identify.py` decides in exact rational arithmetic whether two certificates prove the same orbit (Lemma 8.3).
4. `code/scripts/`
   1. `orbit_list.py`, `run_all.py` the orbits of the paper; proofs, written to `results/NAME.json`.
   2. `sliding.py` the sliding orbit of Theorem 1.1.
   3. `continuation.py` the four branches of Theorem 1.2 (output `verified_extra/branch_*.json`). With the argument `same`
      it treats only the first interval of each branch and shows that it contains the orbit of Theorem 1.1
      (output `verified_extra/same_orbits.json`, a few seconds).
   4. `verify.py` rereads `results/NAME.json` and recomputes every bound, the itinerary certificate and the
      enclosures, with no Newton iteration and no integration; writes `verified/NAME.json`.
   5. `exact_check.py` the four orbits of the Filippov system in exact integer arithmetic; it shares no code with the
      other programs.
   6. `false_chain.py` the zero of F of Remark 5.5 that is not an orbit.
   7. `symmetry.py` which orbits are invariant under the symmetry.
   8. `extras_run.py` the multipliers from the existence proof (Theorem 6.5).
   9. `closed_form_check.py` the second proof of Appendix C.
   10. `compare_single.py` the comparison of Appendix B; writes `compare/NAME.json`.
   11. `exponents.py`, `bifurcation_data.py`, `independent_check.py` numerical estimates, not part of the proofs.
   12. `make_tables.py`, `make_figures.py` the tables and figures of the paper; `pubstyle.py` the colours, lines and legends of the figures,
       and the texts with arrows on their panels.
   13. `distinct.py` the comparisons of itineraries, periods, switching points and multipliers used in the proofs of Theorems 1.1
       to 1.4 (distinct orbits, mirror images, nesting, words), in rational arithmetic, from the enclosures in `verified/`.
   14. `check_all.py` one command for all the checks (see below).
   15. `audit_tables.py` computes all the periodic orbits again from the equations of the paper, with 50 to 110 digits, and compares
       the printed numbers of Theorem 1.1 and of Tables 3, 5, 6, 7 and 12 with the result. It shares no code with
       the proofs and is not part of them. It reads the tables from `tables/printed_tables.tex`.
   16. `audit_figures.py` draws the figures once more, reads every curve, point, box and arrow back from the drawings, and compares
       them with values that it computes itself from the equations of the paper; it is not part of the proofs. It also checks the
       legends, and that the arrow of every text on a figure ends at the object that the text names (`read_figures.py`).
   17. `test_statements.py` compares the formulas and lemmas of the paper on examples with second computations that do not use them
       (about half a minute); not part of the proofs.
5. `code/sim/` a simulator with the exact flow of piecewise-linear systems, used for the Lyapunov exponents.
6. `results/` one file per orbit: system, scaling, itinerary, numbers of pieces, truncation order, the numerical
   solution in hexadecimal floating point notation, and the bounds. `results_pieces/` the certificates with several
   pieces per segment for D10, D13 and D14 (Section 8.7).
7. `verified/`, `verified_extra/`, `compare/` output of the programs above; `data/` numerical data.

In the programs the orbits are named F1, F2, F3 (crossing orbits of the Filippov system), G0 (its sliding orbit), S followed by the word
(Chua's circuit, spiral regime), D0 to D16 (double scroll regime), and by their words alone, such as LLR (Lorenz system with a relay).

## Requirements

Python 3.12 or later, with the versions of the packages used for the paper:

    pip install -r requirements.txt

These are numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2, python-flint 0.9.0 and mpmath 1.4.1. python-flint 0.9.0 contains FLINT 3.6.0, whose
ball arithmetic (formerly Arb) is used for all rigorous bounds; mpmath is used only by the two audit programs. The simulator in `code/sim/` needs
the C compiler `gcc`.

The figures use the letters of CMU Serif, that is, Computer Modern as in the paper (on Debian and Ubuntu the package `fonts-cmu`). Without this font
matplotlib takes its own copy of Computer Modern.

## Checking everything with one command

    cd code
    python3 scripts/check_all.py

This recomputes, from the stored data alone, the 61 proofs with their itinerary certificates, periods, multipliers and
words, the exact check, the symmetry tests, the comparison of the orbits of Theorems 1.1 and 1.2 at $`\beta = 0.83061`$, the comparisons
on which the statements on distinctness, mirror images and nesting rest, the
multipliers of Theorem 6.5 and the second proof for the orbits of Chua's circuit; then it rebuilds every table of the paper in a temporary directory and compares it with the tables in `tables/`. It
ends with "all ... tables agree with the paper" and exit code 0, or names what differs. Bounds of the size of the
rounding errors depend on the linear algebra library and are compared up to a factor of ten. The time is given in
Section 7.5 of the paper.

    python3 scripts/audit_tables.py

checks the printed tables in another way: it uses no code of the proofs and computes the orbits with extended precision from
the equations of the text (one to three minutes). It reports every printed number that differs from its own value by more than the
rounding of the last digit.

    python3 scripts/audit_figures.py

does the same for the ten figures (about two minutes). It prints one line for each check and ends with the number of checks that failed.
`python3 scripts/audit_figures.py spiral lorenz` checks single figures; the names are those of the files `figs/fig_NAME.pdf` written by `make_figures.py`.

Not included in `check_all.py`, because they take longer:

    # the branches of Theorem 1.2, about half an hour
    python3 scripts/continuation.py G0 G1 G2 G3
    # Appendix B, about an hour
    python3 scripts/compare_single.py sweep F1 F2 F3 S1 S2 S4 S8a S16 D1 D3 D7 D16

The second one is run after deleting the files in `compare/`; the setting with pieces and no scaling is skipped for S16
with the environment variable `SKIP_SETTINGS=pieces_unscaled`, and the orbits S16 and D16 need `NCAP=5000`.

The figures and tables are made again by

    python3 scripts/make_figures.py      # writes the ten figures to figs/
    python3 scripts/make_tables.py       # writes the tables to tables/

## Checking single orbits

    cd code
    python3 scripts/verify.py F --force    # the three crossing orbits of the Filippov system
    python3 scripts/sliding.py verify      # the sliding orbit
    python3 scripts/verify.py S --force    # Chua's circuit, spiral regime
    python3 scripts/verify.py D --force    # Chua's circuit, double scroll regime
    python3 scripts/verify.py L --force    # the Lorenz system with a relay

Without `--force` the orbits that already have a file in `verified/` are skipped. Each line of output gives the number of unknowns, the radius of the ball, the result of the itinerary certificate, the
enclosure of the period and the multipliers.

## How to cite

Please cite the paper:

```bibtex
@unpublished{Thiam2027CrossingOrbits,
  author = {Thiam, Abdoulaye},
  title  = {Computer-assisted proofs with certified itineraries and {F}loquet multipliers
            for crossing periodic orbits of piecewise-smooth systems},
  note   = {Preprint},
  year   = {2027}
}
```

The programs and data can be cited as

```bibtex
@misc{Thiam2026CrossingOrbitsCode,
  author       = {Thiam, Abdoulaye},
  title        = {Crossing periodic orbits of piecewise-smooth systems: programs and data},
  howpublished = {GitHub repository,
                  \url{https://github.com/Abdoulaye2210/Crossing-Periodic-Orbits}},
  year         = {2026}
}
```

## License

Copyright 2026, 2027 Abdoulaye Thiam.

Everything in this repository (programs, data, results, figures and tables) is published under the license
[Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
You may use, share and change the material if you name the author, give a link to the license and say what you changed.
The full text of the license is in the file `LICENSE`.
