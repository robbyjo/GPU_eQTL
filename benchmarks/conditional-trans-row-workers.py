#!/usr/bin/env python3
"""Benchmark complete fixed-cis conditional trans fits using reproducible synthetic genotypes."""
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
import tempfile
import time

SEED = 625311
COVARIATES = ["WHI", "CARDIA", "x", "FHS_batch", "WHI_x2", "CARDIA_year2"]
PUBLIC = Path(__file__).resolve().parents[1] / "test/resources/pooled-reference"


def generate(stage, copies, rows):
    rng = random.Random(SEED)
    with (PUBLIC / "data.csv").open() as stream:
        nuisance = list(csv.DictReader(stream))
    with (PUBLIC / "pedigree.tsv").open() as stream:
        pedigree = list(csv.reader(stream, delimiter="\t"))
    ids, response = [], []
    with (stage / "covariates.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", "Group", *COVARIATES])
        for copy in range(copies):
            for row in nuisance:
                sample = f"rep{copy}-{row['ID']}"
                ids.append(sample)
                writer.writerow([sample, row["Group"], *(row[key] for key in COVARIATES)])
                response.append(float(row["y"]) + 0.25 * rng.gauss(0, 1))
    with (stage / "pedigree.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(pedigree[0])
        for copy in range(copies):
            for family in pedigree[1:]:
                writer.writerow([f"rep{copy}-{v}" if v != "0" else v for v in family])
    effects = {1, 7, 30, 64, 120, 380, 550, 985, 1533, 2320}
    with (stage / "dosages.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", *ids])
        for row in range(rows):
            variant = f"1:{100 + row}:A:G" if row < 16 else f"2:{1000 + row}:A:G"
            calls = [rng.randrange(3) for _ in ids]
            writer.writerow([variant, *calls])
            if row in effects:
                beta = 1.1 if row < 16 else 0.7
                for i, call in enumerate(calls):
                    response[i] += beta * (call - 1)
    with (stage / "expression.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", *ids])
        writer.writerow(["synthetic.1", *response])
    (stage / "positions.tsv").write_text("ID\tCHROM\tPOS\nsynthetic.1\t1\t110\n")
    return len(ids)


def fit(command, stage, label, width, mode, env, *, rotation_cache=None):
    output = stage / (label + ".csv")
    args = [*command, "--threads", str(width), "--output", str(output),
            "--mixed-null-cache-dir", str(stage / ("null-" + label)), *mode]
    start = time.perf_counter()
    result = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
    seconds = time.perf_counter() - start
    log = result.stdout.decode(errors="replace")
    if result.returncode:
        raise RuntimeError(log[-5000:])
    limits = re.findall(r"^Conditional genotype tile row-worker limit: (\d+)\s*$", log, re.MULTILINE)
    if len(limits) != 1:
        raise RuntimeError("The benchmark needs a build that reports the conditional row-worker limit")
    if rotation_cache is not None:
        profiles = re.findall(r"^Conditional trans rotation cache: retained_rows=(\d+) locus_rows=(\d+) block_rows=(\d+) limit_bytes=(\d+) full_tile_hits=(\d+)\s*$", log, re.MULTILINE)
        if len(profiles) != 1:
            raise RuntimeError("Candidate must report its trans rotation cache under --profile")
        keys = ("retained_rows", "locus_rows", "block_rows", "limit_bytes", "full_tile_hits")
        rotation_cache.update(zip(keys, map(int, profiles[0])))
    limit = int(limits[0])
    if not 1 <= limit <= width or (width > 1 and limit == 1):
        raise RuntimeError(f"Requested {width} row workers but the run reports a limit of {limit}")
    audit = Path(str(output) + ".conditional.tsv")
    with audit.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 1 or rows[0]["Status"] != "complete":
        raise RuntimeError(f"Unsuccessful {label} analysis")
    hashes = tuple(hashlib.sha256(path.read_bytes()).hexdigest() for path in (output, audit))
    return output, rows[0], hashes, seconds, limit


def analysis_command(stage, java, entry, processors, backend):
    return [java, "-Xmx2g", f"-XX:ActiveProcessorCount={processors}", "-Deqtl.cpu.blas=openblas",
              "-Deqtl.cpu.threads=2", *entry, "--analysis", "eqtl", "--backend", backend, "--precision", "fp64",
              "--genotype", str(stage / "dosages.csv"), "--expression", str(stage / "expression.csv"),
              "--covariates", str(stage / "covariates.csv"), "--genotype-id-column", "ID",
              "--expression-id-column", "ID", "--fixed-covariates", ",".join(COVARIATES),
              "--pedigree", str(stage / "pedigree.tsv"), "--mixed-model", "score",
              "--mixed-null-fitter", "pedigree-block", "--residual-group-column", "Group",
              "--pedigree-group", "FHS", "--trait-missing", "pattern", "--predictor-missing", "error",
              "--reml-max-iterations", "1000", "--trait-positions", str(stage / "positions.tsv"),
              "--mixed-cis-window", "100", "--conditional-backward", "final", "--conditional-p", "5e-8",
              "--conditional-covariance", "fixed-null", "--genotype-block-rows", "256", "--cache-dir", str(stage / "cache")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    application = parser.add_mutually_exclusive_group(required=True)
    application.add_argument("--jar", type=Path)
    application.add_argument("--classpath", help="Compiled application and all runtime dependencies")
    parser.add_argument("--java", default="java")
    parser.add_argument("--copies", type=int, default=48, help="Copies of the public 96-sample template")
    parser.add_argument("--rows", type=int, default=8192)
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.copies < 1 or args.rows <= 2320 or args.pairs < 2 or args.workers < 2:
        parser.error("Use at least one copy, 2,321 rows, two timing pairs and two workers")
    entry = ["-jar", str(args.jar.resolve())] if args.jar else ["-cp", args.classpath, "gov.nih.eqtl.QeQTLAnalysis"]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2")
    with tempfile.TemporaryDirectory(prefix="gpu-eqtl-synthetic-") as temp:
        stage = Path(temp)
        samples = generate(stage, args.copies, args.rows)
        common = analysis_command(stage, args.java, entry, args.workers, "cpu")
        cis, first, _, _, _ = fit(common, stage, "cis", 1, ["--conditional-cis"], env)
        mode = ["--conditional-trans", "--cis-conditioning", "unique", "--conditional-cis-results", str(cis)]
        order = [1, args.workers]
        for pair in range(args.pairs):
            order.extend((1, args.workers) if pair % 2 == 0 else (args.workers, 1))
        timings = {1: [], args.workers: []}
        expected = None
        limits = {}
        for repetition, width in enumerate(order):
            _, row, hashes, seconds, limit = fit(common, stage, "trans-" + str(repetition), width, mode, env)
            if limits.setdefault(width, limit) != limit:
                raise RuntimeError(f"Inconsistent tile row-worker limit for --threads {width}")
            remaining = float(row["RemainingMinLog10P"])
            if (int(row["N"]) != samples or int(row["EligibleTransVariants"]) != args.rows - 16
                    or int(first["Signals"]) < 1 or row["CisHits"] != first["Signals"]
                    or int(row["Signals"]) < 1 or not math.isfinite(remaining) or remaining <= math.log10(5e-8)):
                raise RuntimeError("Unexpected conditioning, stopping or sample count")
            if expected is None:
                expected = hashes
            if hashes != expected:
                raise RuntimeError("Serial and threaded result or audit bytes differ")
            if repetition >= 2:
                timings[width].append(seconds)
        print(json.dumps(dict(seed=SEED, samples=samples, trans_rows=args.rows-16, fixed_cis=int(first["Signals"]),
                              selected_trans=int(row["Signals"]), result_sha256=expected[0], audit_sha256=expected[1],
                              equal_across_runs=len(order), ordered_workers=order[2:], tile_worker_limits=limits, seconds=timings,
                              median_speedup=statistics.median(timings[1])/statistics.median(timings[args.workers])),
                         indent=2))


if __name__ == "__main__":
    main()
