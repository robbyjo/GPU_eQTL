#!/usr/bin/env python3
"""Time complete conditional trans SKAT scans on the public pooled pedigree fixture."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import statistics
import subprocess
import time

PUBLIC = Path(__file__).resolve().parents[1] / "test/resources/pooled-reference"
FIXED = "WHI,CARDIA,x,FHS_batch,WHI_x2,CARDIA_year2"
NUMERIC = {"Statistic", "P_value", "log10P", "REML_logLik", "Max_projected_score"}


def fixture(out):
    with (PUBLIC / "data.csv").open(newline="") as stream:
        data = list(csv.DictReader(stream))
    ids = [row["ID"] for row in data]
    response = [float(row["y"]) for row in data]
    variants = [
        ("1:100:A:C", (1, 9, 49, 56, 71, 81), 12),
        ("1:2600:A:C", (3,), 0),
        ("1:2700:G:T", (3,), 0),
        ("1:5100:A:G", (5, 19, 45, 52, 61, 85), 6),
        ("2:400:C:T", (7, 15, 47, 55, 66, 90), 4),
    ]
    # Nearby neutral singletons and doubletons repeatedly use the same carrier patterns.
    excluded = {i for _, carriers, _ in variants for i in carriers}
    donors = [i for i in range(len(ids)-1) if i not in excluded]
    rng = random.Random(611243)
    patterns = [tuple(rng.sample(donors, 1 + (j % 3 == 0))) for j in range(48)]
    for j in range(320):
        variants.append((f"3:{100 + 135*j}:A:G", patterns[(j // 3) % len(patterns)], 0))
    with (out / "genotype.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", *ids])
        for variant, carriers, effect in variants:
            dosage = [0] * len(ids)
            for i in carriers:
                dosage[i] = 1
                response[i] += effect
            writer.writerow([variant, *dosage])
    with (out / "expression.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", *ids])
        writer.writerow(["trait.1", *response[:-1], "NA"])
    (out / "positions.tsv").write_text("ID\tCHROM\tPOS\ntrait.1\tchr1\t4000\n")
    return len(ids), len(variants)


def close_values(a, b, field):
    if a == b:
        return True
    # Preserve relative accuracy for tail probabilities, including very small values.
    absolute = 1e-300 if field == "P_value" else 1e-10
    return math.isclose(float(a), float(b), rel_tol=2e-7, abs_tol=absolute)


def compare(reference, observed, delimiter):
    with reference.open(newline="") as left, observed.open(newline="") as right:
        before, after = csv.DictReader(left, delimiter=delimiter), csv.DictReader(right, delimiter=delimiter)
        if before.fieldnames != after.fieldnames:
            raise ValueError(f"{observed.name}: changed columns")
        count = 0
        for count, (a, b) in enumerate(zip(before, after, strict=True), 1):
            for field in a:
                av, bv = a[field], b[field]
                if av == bv:
                    continue
                if field in NUMERIC and av != "NA" and bv != "NA" and close_values(av, bv, field):
                    continue
                if field == "P_value_method":
                    # The inversion label includes an FP64 quadrature error estimate.
                    tag = ";estimated-relative-error="
                    law, separator, error = av.partition(tag)
                    other_law, other_separator, other_error = bv.partition(tag)
                    if separator and other_separator and law == other_law and math.isclose(
                            float(error), float(other_error), rel_tol=2e-7, abs_tol=math.ulp(1.0)):
                        continue
                if field == "Variance_components" and av and bv:
                    x = [v.rsplit("=", 1) for v in av.split(";")]
                    y = [v.rsplit("=", 1) for v in bv.split(";")]
                    if len(x) == len(y) and all(i == j and close_values(v, w, field)
                                                 for (i, v), (j, w) in zip(x, y)):
                        continue
                raise ValueError(f"{observed.name} row {count} {field}: {av!r} != {bv!r}")
        return count


def verify_signals(result, audit):
    with result.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not any(r["Stage"] == "trans" and r["Set_ID"] == "2:1-5000"
               and "1:1-5000" in r["Prior_windows"].split(";") for r in rows):
        raise ValueError("Planted trans window with selected cis adjustment missing")
    with audit.open(newline="") as stream:
        diagnostics = list(csv.DictReader(stream, delimiter="\t"))
    if not any(r["Stage"] == "cis" and r["Status"] == "selected" for r in diagnostics):
        raise ValueError("Cis selection missing")
    if any("cap" in r["Status"] or "unestimable-conditional-model" in r["Status"] or
           r["Status"] == "blocked-incomplete-cis" for r in diagnostics):
        raise ValueError("Incomplete conditional scan")
    if not any(r["Stage"] == "trans" and r["Status"] == "no-additional-signal" for r in diagnostics):
        raise ValueError("Full trans stopping scan missing")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="New or empty evidence directory")
    parser.add_argument("--java", default="java")
    parser.add_argument("--pairs", type=int, default=3, help="Timed pairs following one warm-up per schedule")
    args = parser.parse_args()
    root, jar = args.output_dir.resolve(), args.jar.resolve(strict=True)
    if args.pairs < 1 or (root.exists() and (not root.is_dir() or any(root.iterdir()))):
        parser.error("Supply a positive pair count and a new or empty output directory")
    root.mkdir(parents=True, exist_ok=True)
    samples, variants = fixture(root)
    common = [args.java, "-Xmx2g", "-XX:ActiveProcessorCount=4", "-Deqtl.cpu.blas=openblas",
              "-Deqtl.cpu.threads=2", "-jar", str(jar), "--backend", "cpu",
              "--genotype", str(root / "genotype.csv"), "--expression", str(root / "expression.csv"),
              "--covariates", str(PUBLIC / "data.csv"), "--fixed-covariates", FIXED,
              "--pedigree", str(PUBLIC / "pedigree.tsv"), "--genotype-id-column", "ID",
              "--expression-id-column", "ID", "--residual-group-column", "Group", "--pedigree-group", "FHS",
              "--analysis", "skat", "--mixed-model", "score", "--mixed-null-fitter", "pedigree-block",
              "--conditional-trans", "--skat-conditioning", "svd", "--mixed-cis-window", "10000",
              "--trait-positions", str(root / "positions.tsv"), "--conditional-p", "0.001",
              "--conditional-max-signals", "5", "--window-size", "5000", "--window-stride", "2500",
              "--pooled-skat-maf-cutoffs", "0.1", "--set-block-size", "4", "--set-degenerate", "skip",
              "--predictor-missing", "error", "--trait-missing", "pattern", "--reml-max-iterations", "1000",
              "--cache-dir", str(root / "cache")]
    schedules = {"direct": "0", "shared": "256"}
    times = {k: [] for k in schedules}
    scan_times = {k: [] for k in schedules}
    runs = []
    reference = None
    env = dict(os.environ, OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2")
    for pair in range(args.pairs + 1):
        for mode in (("shared", "direct") if pair and pair % 2 == 0 else ("direct", "shared")):
            label = ("warm" if pair == 0 else f"pair-{pair}") + "-" + mode
            result = root / (label + ".csv")
            audit = Path(str(result) + ".sets.tsv")
            command = [*common, "--output", str(result), "--pooled-skat-schedule", mode,
                       "--conditional-cache-mb", schedules[mode]]
            log = root / (label + ".log")
            with log.open("wb") as stream:
                start = time.perf_counter()
                process = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, env=env)
                duration = time.perf_counter() - start
            if process.returncode:
                raise RuntimeError(f"Run failed, inspect {log}")
            counters = re.search(r"^Conditional SKAT scan and checkpoint seconds=([\d.]+), indexed rows=(\d+), read batches=(\d+)$",
                                 log.read_text(), re.MULTILINE)
            if counters is None:
                raise RuntimeError(f"Missing scan counters in {log}")
            scan_seconds, indexed_rows, batches = counters.groups()
            verify_signals(result, audit)
            if reference is None:
                reference = result, audit
            count = compare(reference[0], result, ",")
            audits = compare(reference[1], audit, "\t")
            if pair:
                times[mode].append(duration)
                scan_times[mode].append(float(scan_seconds))
            runs.append(dict(label=label, elapsed_seconds=duration, selected_rows=count, audit_rows=audits,
                             indexed_rows=int(indexed_rows), read_batches=int(batches), scan_seconds=float(scan_seconds), command=command))
    medians = {key: statistics.median(vals) for key, vals in times.items()}
    digest = hashlib.sha256()
    with jar.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    report = dict(samples=samples, variants=variants, jar_sha256=digest.hexdigest(),
                  median_scan_seconds={k: statistics.median(v) for k,v in scan_times.items()},
                  measured_pairs=args.pairs, median_seconds=medians, direct_over_shared=medians["direct"]/medians["shared"],
                  runs=runs)
    (root / "benchmark.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "runs"}, indent=2))


if __name__ == "__main__":
    main()
