#!/usr/bin/env python3
"""Diff two corpus runs' decisions by site and kind (FD1,
docs/architecture/decision-records.md §9).

Each run is a directory of per-scene files named by the scene's line in
the tier file:

  <n>.jsonl  decision logs the corpus replay writes under
             CORPUS_DECISIONS (one JSON object a line: site, kind, line);
  <n>.log    shadow files (POPKERN_COMPLEX_SHADOW_LOG: a test label, a
             tab, the rendered line), with --shadow.

  decision-log-diff.py A B [--shadow] [--results RA RB] [--skip SITE,..]
                           [--show N]

With --results (the runner's per-scene outputs, `<n> PASS|FAIL|TIMEOUT
...`) only scenes that finished with the same verdict in both runs are
compared line for line; verdict changes are listed apart, since a scene
whose result changed may decide differently. Run measurements are masked
(`solve_ms <x>`), and lines are compared as each scene's sorted multiset:
records from parallel stages reach the shadow file in the order their
tasks finish. --skip leaves out sites one run writes and the other never
could (sites new to the shadow file). Exit status 1 when any compared
scene differs.
"""

import argparse
import collections
import json
import os
import re
import sys

MEASURE = re.compile(r"solve_ms [0-9.eE+-]+")


def site_of_line(line):
    words = line.split(" ", 2)
    if words[0] == "Undecided" and len(words) > 1:
        return words[1], "Undecided"
    return words[0], "?"


def read_scene(path, shadow):
    """The scene's records as (site, kind, masked line) tuples."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            raw = raw.rstrip("\n")
            if not raw:
                continue
            if shadow:
                # The text after the label (the last tab: lines written by
                # parallel workers before 2026-12-15 could interleave).
                line = raw.rsplit("\t", 1)[-1]
                site, kind = site_of_line(line)
            else:
                rec = json.loads(raw)
                site, kind, line = rec["site"], rec["kind"], rec["line"]
            out.append((site, kind, MEASURE.sub("solve_ms *", line)))
    return out


def read_run(directory, shadow):
    suffix = ".log" if shadow else ".jsonl"
    run = {}
    for name in os.listdir(directory):
        if name.endswith(suffix):
            run[name[: -len(suffix)]] = read_scene(os.path.join(directory, name), shadow)
    return run


def read_results(path):
    verdicts = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for raw in f:
            words = raw.split()
            if len(words) >= 2 and words[1] in ("PASS", "FAIL", "TIMEOUT"):
                verdicts[words[0]] = words[1]
    return verdicts


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--shadow", action="store_true")
    ap.add_argument("--results", nargs=2, metavar=("RA", "RB"))
    ap.add_argument("--skip", default="")
    ap.add_argument("--show", type=int, default=20)
    args = ap.parse_args()
    skip = {s for s in args.skip.split(",") if s}

    run_a = read_run(args.a, args.shadow)
    run_b = read_run(args.b, args.shadow)
    scenes = sorted(set(run_a) | set(run_b), key=lambda s: (len(s), s))
    verdict_changes = []
    if args.results:
        va, vb = read_results(args.results[0]), read_results(args.results[1])
        compared = []
        for s in sorted(set(va) | set(vb), key=lambda s: (len(s), s)):
            a, b = va.get(s), vb.get(s)
            if a != b:
                verdict_changes.append((s, a, b))
            elif a in ("PASS", "FAIL"):
                compared.append(s)
        scenes = compared

    totals = collections.defaultdict(lambda: [0, 0, 0, 0])
    differing = []
    by_site = collections.Counter()
    for s in scenes:
        a = [r for r in run_a.get(s, []) if r[0] not in skip]
        b = [r for r in run_b.get(s, []) if r[0] not in skip]
        for side, recs in ((0, a), (1, b)):
            keys = collections.Counter((r[0], r[1]) for r in recs)
            for k, n in keys.items():
                totals[k][side] += n
                totals[k][side + 2] += 1
        ca, cb = collections.Counter(a), collections.Counter(b)
        if ca != cb:
            only_a = ca - cb
            only_b = cb - ca
            sites = sorted({r[0] for r in only_a} | {r[0] for r in only_b})
            for site in sites:
                by_site[site] += 1
            differing.append((s, only_a, only_b))

    print(f"scenes compared: {len(scenes)}")
    if args.results:
        print(f"verdict changes (not compared): {len(verdict_changes)}")
        moves = collections.Counter((a, b) for _, a, b in verdict_changes)
        for (a, b), n in sorted(moves.items(), key=lambda kv: -kv[1]):
            print(f"  {a} -> {b}: {n}")
    print(f"{'site':<40} {'kind':<10} {'records A':>10} {'records B':>10} {'scenes A':>9} {'scenes B':>9}")
    for (site, kind), (ra, rb, sa, sb) in sorted(totals.items()):
        mark = "" if (ra, sa) == (rb, sb) else "  *"
        print(f"{site:<40} {kind:<10} {ra:>10} {rb:>10} {sa:>9} {sb:>9}{mark}")
    print(f"scenes whose records differ: {len(differing)}")
    for site, n in by_site.most_common():
        print(f"  {site}: {n} scenes")
    for s, only_a, only_b in differing[: args.show]:
        print(f"-- scene {s}")
        for r in sorted(only_a.elements()):
            print(f"   A only: {r[2][:200]}")
        for r in sorted(only_b.elements()):
            print(f"   B only: {r[2][:200]}")
    return 1 if differing else 0


if __name__ == "__main__":
    sys.exit(main())
