#!/usr/bin/env python3
"""Accuracy studies on the reference mesh (18_accuracy_ref.yaml, study accuracyC8ax): iterative error, time step and
time scheme, axial cells at a fixed time step, sub-meshes per stroke, and the uncertainty budget of the damping force.

Every case is compared with the case of the same orifice count and speed in the reference matrix (matrixC8ax: curvature
size 8, axial cells of 0.1 mm, Euler, Co_max 1, two outer correctors, K = 4).

usage: accuracy_numbers.py [--runs DIR] [--tables DIR] [section ...]

  --runs    directory holding the study directories                                        default: runs
  --tables  directory into which the section budget writes accuracy_budget.csv             default: tables

sections (default: all):
  iter      iterative error: 4 and 8 outer correctors against 2
  time      Courant limits 1, 0.5, 0.25 (Euler) and 1, 0.5 (backward)
  axial     axial cell sizes 0.2, 0.1, 0.05 mm at about the same time step (Co_max 0.25, 0.5, 1) and at the same
            Courant limit (Co_max 1)
  segments  sub-meshes per stroke K = 1, 2, 3, 4, 6
  budget    contributions to the uncertainty of the damping force at three conditions: the observed changes times the
            safety factor (1.25 or 3), combined with the in-plane uncertainty of verification_numbers.py with the same
            factor (root sum of squares); writes accuracy_budget.csv
"""

import argparse
import contextlib
import io
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verification_numbers as vn  # noqa: E402
from figdata import configure, summary  # noqa: E402

RUNS = "runs"               # directory holding the study directories (set in main)
TABLES = "tables"           # directory of the derived CSV tables (set in main)
MAT, AUX = "matrixC8ax", "studiesC8ax"
FURTHER = "furtherC8ax"     # further cases on the reference mesh (17_further_ref.yaml)
ACC = "accuracyC8ax"        # accuracy studies on the reference mesh (18_accuracy_ref.yaml)


def S(path):
    return summary(os.path.join(RUNS, path))


def ref(n, v):
    return S("%s/N%d_v%s" % (MAT, n, v))


def dev(a, b, key="F_damp_mean_N"):
    """Relative change of `key` of case a against case b, per cent."""
    return 100.0 * (a[key] / b[key] - 1.0)


def line(label, s, r):
    return "  %-24s F %.5f N  dF %+6.3f%%  dE %+6.3f%%  dCd %+6.3f%%  dFmax %+6.2f%%  steps %7d (x%.2f)" % (
        label, s["F_damp_mean_N"], dev(s, r), dev(s, r, "E_diss_J"), dev(s, r, "Cd_effective"),
        dev(s, r, "F_damp_max_N"), s["solver_steps"], s["solver_steps"] / r["solver_steps"])


def first_order_fit(h, f):
    """Least-squares expansion f0 + c h (Eca and Hoekstra 2014); returns f0."""
    return np.polyfit(h, f, 1)[1]


def iterative(cases):
    return max(abs(dev(S(ACC + "/" + c), ref(n, v))) for c, n, v in cases)


def time_range(v):
    """Range of the five time settings of N = 2 at speed v, per cent of the reference."""
    f = [ref(2, v)["F_damp_mean_N"]] + [S(c)["F_damp_mean_N"] for c in (
        "%s/co05_N2_v%s" % (AUX, v), "%s/co025_N2_v%s" % (ACC, v), "%s/bw_N2_v%s" % (ACC, v),
        "%s/bwco05_N2_v%s" % (ACC, v))]
    return f, 100.0 * (max(f) - min(f)) / f[0]


def axial_fixed(n):
    """Damping forces of h_f = 0.2, 0.1, 0.05 mm at about the same time step."""
    mid = "%s/co05_N2_v1.0" % AUX if n == 2 else "%s/co05_N10_v1.0" % ACC
    return [S(c)["F_damp_mean_N"] for c in ("%s/ax02co025_N%d_v1.0" % (ACC, n), mid, "%s/ax005_N%d_v1.0" % (AUX, n))]


# ---------------------------------------------------------------------------------------------- iter
def sec_iter():
    print("== iterative error: outer correctors 4 and 8 against 2")
    for name, n, v in (("it4_N2_v0.025", 2, "0.025"), ("it4_N2_v1.0", 2, "1.0"), ("it4_N2_v4.0", 2, "4.0"),
                       ("it4_N10_v1.0", 10, "1.0"), ("it8_N2_v1.0", 2, "1.0"), ("it8_N2_v4.0", 2, "4.0")):
        r = ref(n, v)
        print(line(name, S(ACC + "/" + name), r), " F_damp/(p0 A_m) %.1e" % r["damping_to_spring_ratio"])


# ---------------------------------------------------------------------------------------------- time
def sec_time():
    print("== time step: Euler Co 1 / 0.5 / 0.25, backward Co 1 / 0.5 (axial cells 0.1 mm)")
    for v in ("1.0", "4.0"):
        r = ref(2, v)
        print(" N2 %s m/s" % v)
        for lab, c in (("Euler Co 0.5", "%s/co05_N2_v%s" % (AUX, v)), ("Euler Co 0.25", "%s/co025_N2_v%s" % (ACC, v)),
                       ("backward Co 1", "%s/bw_N2_v%s" % (ACC, v)), ("backward Co 0.5", "%s/bwco05_N2_v%s" % (ACC, v))):
            print(line(lab, S(c), r))
        f, rng = time_range(v)
        print("  Euler changes %+.3f%%, %+.3f%%: ratio of successive changes %.2f" % (
            100 * (f[1] / f[0] - 1), 100 * (f[2] / f[1] - 1), (f[2] - f[1]) / (f[1] - f[0])))
        print("  backward Co 0.5 vs Euler Co 0.25 %+.3f%%, backward Co 1 vs Euler Co 0.5 %+.3f%%" % (
            100 * (f[4] / f[2] - 1), 100 * (f[3] / f[1] - 1)))
        print("  range of the five settings %.2f%% of the reference" % rng)
    print(" N10 1 m/s")
    print(line("Euler Co 0.5", S(ACC + "/co05_N10_v1.0"), ref(10, "1.0")))


# ---------------------------------------------------------------------------------------------- axial
def sec_axial():
    print("== axial cells h_f = 0.2, 0.1, 0.05 mm (C = 8, N at 1 m/s)")
    h = np.array([0.2, 0.1, 0.05])
    for n in (2, 10):
        coupled = [S("%s/ax02_N%d_v1.0" % (AUX, n))["F_damp_mean_N"], ref(n, "1.0")["F_damp_mean_N"],
                   S("%s/ax005_N%d_v1.0" % (AUX, n))["F_damp_mean_N"]]
        for lab, f in (("fixed time step (Co 0.25/0.5/1)", axial_fixed(n)), ("same Courant limit (Co 1)", coupled)):
            f = np.array(f)
            e21, e32 = f[1] - f[0], f[2] - f[1]
            print(" N%d %s: F %s N; changes %+.2f%%, %+.2f%%" % (
                n, lab, " ".join("%.5f" % x for x in f), 100 * e21 / f[0], 100 * e32 / f[1]))
            if e21 * e32 > 0:
                f0 = first_order_fit(h, f)
                print("   apparent order %.2f; first-order expansion f0 %.5f N (0.1 mm %+.2f%% above); "
                      "GCI of 0.05 mm with p = 1: %.2f%% (Fs 1.25), %.2f%% (Fs 3)" % (
                          math.log(e21 / e32) / math.log(2.0), f0, 100 * (f[1] / f0 - 1),
                          125 * abs(e32) / f[2], 300 * abs(e32) / f[2]))
            else:
                print("   not monotone: half range %.2f%% of 0.1 mm" % (50 * (f.max() - f.min()) / f[1]))


# ---------------------------------------------------------------------------------------------- segments
def sec_segments():
    print("== sub-meshes per stroke (N = 2)")
    for v, cases in (("1.0", (ACC + "/seg_K1", ACC + "/seg_K2", AUX + "/seg_K3", None, AUX + "/seg_K6")),
                     ("4.0", (ACC + "/seg_K2_v4.0",))):
        r = ref(2, v)
        for c in cases:
            s = r if c is None else S(c)
            jumps = s.get("mass_jumps_rel") or []
            print(line("K=4 (ref) %s m/s" % v if c is None else c, s, r),
                  " switches %d  jump %.1e  drift %.1e" % (len(jumps), max([abs(x) for x in jumps] or [0.0]),
                                                           s["mass_drift_max_rel"]))


# ---------------------------------------------------------------------------------------------- budget
def sec_budget():
    """Contributions to the uncertainty of the damping force of the reference mesh, per cent; None: not computed."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            vn.RUNS, vn.TABLES = RUNS, TABLES
            if not vn.EXT:
                vn.sec_inplane()
    except FileNotFoundError:
        # the in-plane coefficients need results/timeseries.csv, which the published dataset does not contain
        print("  (in-plane uncertainty not available: the cases of the in-plane levels have no time series)")
    seg = max(abs(dev(S(c), ref(2, "1.0"))) for c in (AUX + "/seg_K3", AUX + "/seg_K6", ACC + "/seg_K2"))
    f0 = first_order_fit(np.array([0.2, 0.1, 0.05]), np.array(axial_fixed(2)))
    a10 = axial_fixed(10)
    cols = [
        ("N2 1 m/s", "N2 1", dict(
            iterative=iterative((("it4_N2_v1.0", 2, "1.0"), ("it8_N2_v1.0", 2, "1.0"))),
            time=time_range("1.0")[1], axial=100 * (axial_fixed(2)[1] / f0 - 1), segments=seg, transfer=None)),
        ("N2 4 m/s", "N2 4", dict(
            iterative=iterative((("it4_N2_v4.0", 2, "4.0"), ("it8_N2_v4.0", 2, "4.0"))),
            time=time_range("4.0")[1], axial=None, segments=abs(dev(S(ACC + "/seg_K2_v4.0"), ref(2, "4.0"))),
            transfer=abs(dev(S(FURTHER + "/cvw_N2_v4.0"), ref(2, "4.0"))))),
        ("N10 1 m/s", "N10 1", dict(
            iterative=iterative((("it4_N10_v1.0", 10, "1.0"),)),
            time=abs(dev(S(ACC + "/co05_N10_v1.0"), ref(10, "1.0"))),
            axial=50 * (max(a10) - min(a10)) / a10[1], segments=None, transfer=None))]
    keys = ("iterative", "time", "axial", "segments", "transfer")
    # a contribution not computed at a condition is taken from the first condition where it was computed
    filled = {k: next(c[k] for _, _, c in cols if c[k] is not None) for k in keys}
    print("== uncertainty budget of the estimated damping force (per cent; (x): taken from another column)")
    rows = []
    for lab, ext, c in cols:
        vals = {k: (c[k] if c[k] is not None else filled[k]) for k in keys}
        rss = math.sqrt(sum(x ** 2 for x in vals.values()))
        e = vn.EXT.get(ext)
        u, u3 = (100 * e["U"] / e["fm"], 100 * e["U3"] / e["fm"]) if e else (float("nan"), float("nan"))
        # the observed changes are multiplied by the safety factor of the in-plane part before they are combined
        r125, r3 = 1.25 * rss, 3.0 * rss
        tot, tot3 = math.sqrt(r125 ** 2 + u ** 2), math.sqrt(r3 ** 2 + u3 ** 2)
        print("  %-10s  %s  RSS %.2f (x1.25 %.2f, x3 %.2f)  in-plane U %.1f (Fs 3: %.1f)  total %.1f (Fs 3: %.1f)" % (
            lab, "  ".join("%s %s" % (k, ("%.2f" if c[k] is not None else "(%.2f)") % vals[k]) for k in keys),
            rss, r125, r3, u, u3, tot, tot3))
        rows.append([lab] + ["%.3f%s" % (vals[k], "" if c[k] is not None else "*") for k in keys]
                    + ["%.3f" % rss, "%.3f" % r125, "%.3f" % r3, "%.2f" % u, "%.2f" % u3, "%.2f" % tot,
                       "%.2f" % tot3])
    os.makedirs(TABLES, exist_ok=True)
    path = os.path.join(TABLES, "accuracy_budget.csv")
    with open(path, "w") as f:
        f.write("# contributions to the uncertainty of the estimated damping force, per cent: observed changes on the "
                "reference mesh (*: not computed for the condition, taken from another one), their root sum of squares "
                "rss and rss times the safety factors 1.25 and 3, the in-plane uncertainty U of the estimate with the "
                "factors 1.25 and 3, and the totals (root sum of squares) for the two factors\n")
        f.write("condition,iterative,time_step,axial,sub_meshes,field_transfer,rss,rss_Fs1.25,rss_Fs3,inplane_U,"
                "inplane_U_Fs3,total,total_Fs3\n")
        for r in rows:
            f.write(",".join(r) + "\n")
    print("  wrote %s" % path)


SECTIONS = ("iter", "time", "axial", "segments", "budget")


def main(argv=None):
    global RUNS, TABLES
    ap = argparse.ArgumentParser(description="Accuracy studies on the reference mesh.")
    ap.add_argument("--runs", default="runs", help="directory holding the study directories (default: runs)")
    ap.add_argument("--tables", default="tables", help="directory of the derived CSV tables (default: tables)")
    ap.add_argument("sections", nargs="*", metavar="section", help="any of %s (default: all)" % " ".join(SECTIONS))
    args = ap.parse_args(argv)
    bad = [x for x in args.sections if x not in SECTIONS]
    if bad:
        ap.error("unknown section(s): %s" % " ".join(bad))
    RUNS, TABLES = args.runs, args.tables
    configure(runs=RUNS, tables=TABLES)
    for s in args.sections or SECTIONS:
        globals()["sec_" + s]()
        print()


if __name__ == "__main__":
    sys.exit(main())
