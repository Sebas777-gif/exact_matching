#!/usr/bin/env python3
"""Matching distance between noisy circles, over a grid of parameters.

Each point cloud is generated with circles.py, given a function value, and
turned into a minimal presentation with function_delaunay --minpres DIM. The
function is a codensity by default, so that the sublevel bifiltration adds
points in dense regions first and outliers late (Alonso, Kerber, Lam,
Lesnick, Section 1):

  codensity      minus a Gaussian kernel density estimate with Silverman's
                 bandwidth h = (n (d+2) / 4)^(-1/(d+4)), the same values as
                 functions.py density (scikit-learn), computed here with numpy
  codensity-knn  the distance to the k-th nearest neighbour (--knn-k, default 5)
  eccentricity, height, random
                 from functions.py Then build/play computes
the matching distance of two such presentations with the level-line version
of the algorithm (--distance --split-depth 8 --level-lines 20000), after AIDA.

Two modes:

Same parameters (default). For every combination of SCALE, NOISE and
OUTLIERS (with OUTLIERS at most SCALE / 2), the two circles differ only in
the seed (seeds A and B). This measures the sampling variation.
Results: tests/circle_results.txt.

  ./bench_circles.py                     run everything, resuming where it stopped
  ./bench_circles.py --max-scale 100     only SCALE <= 100
  ./bench_circles.py --list              print the pairs without running them

Varying one parameter (--vary scale|noise|outliers). One parameter runs over
its values and each circle is compared with the circle at a reference value
(--reference), all with seed A. With one seed, the circles share their random
draws: the circle points of a smaller SCALE are the first points of the
larger one, and circles that differ in NOISE or OUTLIERS differ only in the
noise amplitude or in the extra points. One more pair per setting compares the
reference circle for seeds A and B, as the baseline of the sampling variation.
Results: tests/circle_results_vary_<parameter>.txt.

  ./bench_circles.py --vary scale        every SCALE against 100, outliers 0, every noise
  ./bench_circles.py --vary outliers     every OUTLIERS (with 0) against 0, scale 100, every noise
  ./bench_circles.py --vary noise        every NOISE against 0.01, scale 100, outliers 0

The fixed parameters can be changed with --scales, --noises and
--outlier-counts (lists), the reference with --reference.

In both modes the pairs run from small to large. Each result is appended to
the results file right after its run, so Ctrl+C loses at most the running
pair; the next start skips every pair already in the file. When all pairs are
done, the file is aligned with tabs. --fresh starts the file over.

Ctrl+N skips the running pair (recorded as ???). Pairs that were skipped, timed
out or failed are not retried on resume; use --retry for that.

--a0 only maximizes F over the A0 vertices, with the red/green insertion and
the bar-box bound (--bound, default barbox), without the local phase: a lower
bound on the matching distance. Its results go to tests/circle_results_a0.txt
(with --vary, tests/circle_results_vary_<parameter>_a0.txt).

The generated instances are kept in data_benchmarks/circles/ and reused.
"""

import argparse
import itertools
import os
import shutil
import signal
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

import bench
from bench import ROOT, STATS, Results

SCALES = [10, 20, 30, 40, 50, 75, 100, 150, 250, 350, 500]
NOISES = [0.01, 0.03, 0.05, 0.1, 0.2]
OUTLIERS = [2, 4, 6, 8, 10, 15, 20, 30, 50]

GEN_DIR = ROOT / "data_benchmarks" / "generate_function_delaunay_datasets"
INSTANCE_DIR = ROOT / "data_benchmarks" / "circles"

# --vary: values of the varied parameter, its default reference, and the
# defaults of the fixed parameters (scales, noises, outlier counts).
VARY = {
    "scale":    dict(values=SCALES, reference=100, scales=None, noises=NOISES, outliers=[0]),
    "outliers": dict(values=[0] + OUTLIERS, reference=0, scales=[100], noises=NOISES,
                     outliers=None),
    "noise":    dict(values=NOISES, reference=0.01, scales=[100], noises=None, outliers=[0]),
}
PARAMS = ["scale", "noise", "outliers"]
# Columns that stay empty without the local phase (--a0).
DISTANCE_STATS = {"distance", "distance_decimal", "distance_status", "local_evaluations"}


def number(x):
    return f"{x:g}"


def key_of(c):
    """A circle (scale, noise, outliers, seed) as strings, as in the results file."""
    return (str(c[0]), number(c[1]), str(c[2]), str(c[3]))


def same_parameter_pairs(args):
    """Same mode: pairs of circles with seeds A and B, smallest first."""
    combos = [(s, n, o) for s, o, n in itertools.product(SCALES, OUTLIERS, NOISES)
              if 2 * o <= s and s <= args.max_scale]
    combos.sort(key=lambda c: (c[0], c[2], c[1]))
    a, b = args.seeds
    return [((s, n, o, a), (s, n, o, b)) for s, n, o in combos]


def vary_pairs(args):
    """--vary mode: each value against the reference, plus the baseline per setting."""
    v = VARY[args.vary]
    ref = args.reference if args.reference is not None else v["reference"]
    scales = args.scales or v["scales"] or [None]
    noises = args.noises or v["noises"] or [None]
    outliers = args.outlier_counts if args.outlier_counts is not None else v["outliers"]
    outliers = outliers or [None]
    a, b = args.seeds
    pairs = []
    for s, n, o in itertools.product(scales, noises, outliers):
        def circle(x, seed):
            c = {"scale": s, "noise": n, "outliers": o}
            c[args.vary] = x
            return (c["scale"], c["noise"], c["outliers"], seed)
        r = circle(ref, a)
        if 2 * r[2] > r[0]:
            continue
        pairs.append((r, circle(ref, b)))           # baseline: seeds A and B
        for x in v["values"]:
            c = circle(x, a)
            if x != ref and 2 * c[2] <= c[0]:
                pairs.append((c, r))
    pairs = [p for p in pairs if max(p[0][0], p[1][0]) <= args.max_scale]
    # Rough cost: the total number of points of the two circles.
    pairs.sort(key=lambda p: (p[0][0] + p[0][2] + p[1][0] + p[1][2], p))
    return pairs, ref


def find_function_delaunay(path):
    for p in [path, os.environ.get("FUNCTION_DELAUNAY"),
              Path.home() / "function_delaunay" / "main", shutil.which("function_delaunay")]:
        if p and os.access(p, os.X_OK):
            return str(p)
    sys.exit("error: function_delaunay not found. Pass --function-delaunay or set "
             "$FUNCTION_DELAUNAY.")


def check(cmd, what, stdout=None):
    r = subprocess.run([str(c) for c in cmd], stdout=stdout or subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{what} failed (exit {r.returncode}):\n{r.stderr.strip()[-2000:]}")


def codensity(points):
    """Minus the Gaussian kernel density estimate at each point, with Silverman's
    bandwidth as in scikit-learn's KernelDensity(bandwidth="silverman"), which
    functions.py density uses: dense points get the smallest values."""
    n, d = points.shape
    h = (n * (d + 2) / 4) ** (-1 / (d + 4))
    k = np.exp(-cdist(points, points, "sqeuclidean") / (2 * h * h))
    return -k.sum(axis=1) / (n * (2 * np.pi * h * h) ** (d / 2))


def knn_codensity(points, k):
    """Distance from each point to its k-th nearest other point."""
    dist = np.sort(cdist(points, points), axis=1)
    return dist[:, min(k, len(points) - 1)]   # column 0 is the point itself


def function_values(args, points_file, out_file):
    """Writes the points of points_file with their function value appended."""
    if args.function in ("codensity", "codensity-knn"):
        pts = np.loadtxt(points_file, ndmin=2)
        f = codensity(pts) if args.function == "codensity" else knn_codensity(pts, args.knn_k)
        out_file.write_text("".join(f"{x!r} {y!r} {v!r}\n"
                                    for (x, y), v in zip(pts.tolist(), f.tolist())))
        return
    with out_file.open("w") as out:
        check([sys.executable, GEN_DIR / "functions.py", points_file, args.function],
              "functions.py", stdout=out)


def instance(args, scale, noise, outliers, seed):
    """The minimal presentation for one point cloud, generated if missing."""
    stem = f"circle_scale_{scale}_noise_{number(noise)}_outliers_{outliers}_seed_{seed}"
    scc = INSTANCE_DIR / f"{stem}_{args.function_tag}.scc.minpres_{args.dim}"
    if scc.exists():
        return scc
    INSTANCE_DIR.mkdir(parents=True, exist_ok=True)
    points = INSTANCE_DIR / f"{stem}.txt"
    if not points.exists():
        check([sys.executable, GEN_DIR / "circles.py", scale, noise, outliers,
               "--seed", seed, "--dir", INSTANCE_DIR], "circles.py")
    with_f = INSTANCE_DIR / f"{stem}_{args.function_tag}.txt"
    if not with_f.exists():
        tmp = with_f.with_suffix(".part")
        function_values(args, points, tmp)
        tmp.rename(with_f)
    tmp = scc.with_name(scc.name + ".part")
    check([args.function_delaunay, "--minpres", args.dim, with_f, tmp], "function_delaunay")
    tmp.rename(scc)    # only complete files get the final name
    return scc


def distinct_grades(path):
    """Number of distinct bigrades in an scc2020 file."""
    lines = path.read_text().splitlines()
    return len({tuple(l.split(";")[0].split()[:2]) for l in lines[3:] if l.strip()})


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vary", choices=list(VARY),
                   help="compare circles that differ in this parameter (default: same "
                        "parameters, different seeds)")
    p.add_argument("--reference", type=float, metavar="X",
                   help="with --vary: the value every circle is compared with (default: 100 "
                        "for scale, 0 for outliers, 0.01 for noise)")
    p.add_argument("--scales", type=int, nargs="+", metavar="N",
                   help="with --vary: the fixed scales (default: 100)")
    p.add_argument("--noises", type=float, nargs="+", metavar="X",
                   help="with --vary: the fixed noise levels (default: all)")
    p.add_argument("--outlier-counts", type=int, nargs="+", metavar="N",
                   help="with --vary: the fixed outlier counts (default: 0)")
    p.add_argument("--play", default=os.environ.get("PLAY_BIN") or str(ROOT / "build/play"),
                   help="play binary (default: $PLAY_BIN or build/play)")
    p.add_argument("--function-delaunay", metavar="PATH",
                   help="function_delaunay binary (default: $FUNCTION_DELAUNAY or "
                        "~/function_delaunay/main)")
    p.add_argument("--function", default="codensity",
                   choices=["codensity", "codensity-knn", "eccentricity", "height", "random"],
                   help="function value per point (default: codensity, see above)")
    p.add_argument("--knn-k", type=int, default=5, metavar="K",
                   help="with --function codensity-knn: which neighbour (default: 5)")
    p.add_argument("--dim", type=int, default=1, help="homology dimension (default: 1)")
    p.add_argument("--seeds", type=int, nargs=2, default=[0, 1], metavar=("A", "B"),
                   help="circles.py seeds (default: 0 1)")
    p.add_argument("--max-scale", type=int, default=max(SCALES), metavar="N",
                   help="only run pairs whose circles have SCALE <= N")
    p.add_argument("--timeout", type=float, default=None, metavar="S",
                   help="seconds per play run (default: none; Ctrl+N skips by hand)")
    p.add_argument("--split-depth", type=int, default=8, metavar="D", help="(default: 8)")
    p.add_argument("--level-lines", type=int, default=20000, metavar="L", help="(default: 20000)")
    p.add_argument("--max-candidates", type=int, default=500, metavar="K", help="(default: 500)")
    p.add_argument("--samples", type=int, default=50, metavar="K", help="(default: 50)")
    p.add_argument("--seed", type=int, default=1, metavar="N",
                   help="play's random seed for the samples (default: 1)")
    p.add_argument("--a0", action="store_true",
                   help="only max F on the A0 vertices (incremental, with --bound), no "
                        "local phase; results in tests/circle_results[_vary_<p>]_a0.txt")
    p.add_argument("--bound", choices=["barbox", "both", "variation", "lipschitz"],
                   default=None, help="face bound of the incremental insertion "
                                      "(default: barbox with --a0, otherwise both)")
    p.add_argument("--results", type=Path,
                   help="results file (default: tests/circle_results.txt, with --vary "
                        "tests/circle_results_vary_<parameter>.txt)")
    p.add_argument("--fresh", action="store_true", help="start the results file over")
    p.add_argument("--list", action="store_true", help="only print the pairs and exit")
    p.add_argument("--retry", action="store_true",
                   help="run again the pairs recorded as skipped (???), timeout or error")
    args = p.parse_args()
    if not args.vary and (args.reference is not None or args.scales or args.noises
                          or args.outlier_counts is not None):
        p.error("--reference, --scales, --noises and --outlier-counts need --vary")
    if args.vary and args.reference is not None and args.vary != "noise":
        if args.reference != int(args.reference):
            p.error(f"--reference must be a whole number for {args.vary}")
        args.reference = int(args.reference)
    fixed = {"scale": "--scales", "noise": "--noises", "outliers": "--outlier-counts"}
    if args.vary and getattr(args, fixed[args.vary].lstrip("-").replace("-", "_")):
        p.error(f"{fixed[args.vary]} is the varied parameter")
    if args.knn_k < 1:
        p.error("--knn-k must be at least 1")
    # The function as it appears in instance names and in the results header.
    args.function_tag = (f"codensity-knn{args.knn_k}" if args.function == "codensity-knn"
                         else args.function)
    args.play = str(Path(args.play).resolve())
    name = f"circle_results_vary_{args.vary}" if args.vary else "circle_results"
    name += "_a0.txt" if args.a0 else ".txt"
    args.results = (args.results or ROOT / "tests" / name).resolve()
    args.function_delaunay = find_function_delaunay(args.function_delaunay)
    if not os.access(args.play, os.X_OK):
        sys.exit(f"error: play not executable: {args.play}")
    # What bench.run_play and bench.play_stats expect.
    args.aida, args.a0_only, args.incremental, args.distance = True, False, True, not args.a0
    args.no_skip = False
    args.bound = args.bound or ("barbox" if args.a0 else "both")
    return args


def main():
    sys.stdout.reconfigure(line_buffering=True)
    args = parse_args()
    os.chdir(ROOT)

    settings = {"function": args.function_tag, "dim": args.dim,
                "seeds": f"{args.seeds[0]} {args.seeds[1]}", "max_F": bench.evaluated(args)}
    if args.vary:
        pairs, ref = vary_pairs(args)
        settings = {"vary": args.vary, "reference": number(ref), **settings}
        title = (f"Benchmark: matching distance between circles that differ in {args.vary} "
                 f"(bench_circles.py --vary {args.vary})")
        # Both circles in full: the varied circle and its reference.
        key_columns = [f"{p}_{x}" for x in "ab" for p in PARAMS + ["seed"]]
        key = lambda pair: key_of(pair[0]) + key_of(pair[1])
        label = lambda pair: " vs ".join(
            f"(scale {c[0]}, noise {number(c[1])}, outliers {c[2]}, seed {c[3]})" for c in pair)
    else:
        pairs = same_parameter_pairs(args)
        title = "Benchmark: matching distance between two noisy circles (bench_circles.py)"
        key_columns = PARAMS
        key = lambda pair: key_of(pair[0])[:3]
        label = lambda pair: (f"scale {pair[0][0]}, noise {number(pair[0][1])}, "
                              f"outliers {pair[0][2]}")
    stat_columns = [s for s in STATS if not (args.a0 and s in DISTANCE_STATS)]
    columns = key_columns + ["grades_a", "grades_b", *stat_columns, "seconds"]
    if not pairs:
        sys.exit("No pairs to run. With --vary, every pair contains the reference circle, so "
                 "--max-scale must be at least its scale.")
    if args.list:
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)   # quiet when piped into head
        for i, pair in enumerate(pairs, 1):
            print(f"[{i}/{len(pairs)}] {label(pair)}")
        return 0

    if args.a0:
        title = title.replace("matching distance", "max F on A0 vertices")[:-1] + " --a0)"
    results = Results(args.results, title, settings,
                      {"play": args.play, "function_delaunay": args.function_delaunay},
                      columns, args.fresh)
    first = len(key_columns) + 2   # the a0_lines column
    unfinished = {"???", "timeout", "error"}
    rows = {tuple(r[:len(key_columns)]): r for r in results.rows}
    done = {k for k, r in rows.items() if len(r) > first and r[first]
            and not (args.retry and r[first] in unfinished)}
    if args.retry and len(done) < len(rows):
        # Drop the rows that are run again, so that each pair keeps one row.
        keep = [r for k, r in rows.items() if k in done]
        header = [l for l in args.results.read_text().splitlines() if l.startswith("#")]
        args.results.write_text("\n".join(header + ["\t".join(columns)]
                                          + ["\t".join(r) for r in keep]) + "\n")

    def stop(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, stop)
    bench.listen_for_ctrl_n()

    print(f"play: {args.play}\nresults: {args.results}\n{len(pairs)} pairs, "
          f"{len(done & {key(p) for p in pairs})} already done. "
          "Ctrl+N skips a pair, Ctrl+C stops.")
    try:
        for i, pair in enumerate(pairs, 1):
            k = key(pair)
            if k in done:
                continue
            print(f"[{i}/{len(pairs)}] {label(pair)}")
            try:
                a, b = (instance(args, *c) for c in pair)
            except RuntimeError as e:
                print(f"  instance: {e}")
                results.append([*k, "", "", "error", *[""] * (len(stat_columns) - 1), ""])
                continue
            ga, gb = distinct_grades(a), distinct_grades(b)
            print(f"  {a.name}, {b.name}: {ga} + {gb} distinct grades")
            r = bench.run_play(args, [a, b])
            stats = bench.play_stats(r, args)
            print("  play: " + bench.outcome(r, stats))
            fields = dict(zip(STATS, bench.stat_fields(r, stats)))
            results.append([*k, ga, gb, *(fields[c] for c in stat_columns), r.seconds])
    except KeyboardInterrupt:
        print("\nInterrupted. Completed rows are kept; run again to resume.", file=sys.stderr)
        return 130
    results.align()
    print(f"Done. Results: {args.results}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
