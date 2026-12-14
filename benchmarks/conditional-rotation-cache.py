#!/usr/bin/env python3
"""Compare complete conditional fits across two GPU_eQTL packages on synthetic data."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import statistics
import tempfile


def jar_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--backend", choices=("cpu", "cuda", "opencl"), default="cpu")
    parser.add_argument("--cache-mib", type=int, nargs="+", default=[34, 73])
    parser.add_argument("--copies", type=int, default=24)
    parser.add_argument("--rows", type=int, default=6144)
    parser.add_argument("--pairs", type=int, default=3)
    args = parser.parse_args()
    if args.rows <= 2320 or args.copies < 1 or args.pairs < 2 or min(args.cache_mib) < 0:
        parser.error("Use at least 2,321 rows, one sample copy, two timing pairs and nonnegative budgets")
    jars = [args.baseline.resolve(), args.candidate.resolve()]
    if not all(p.is_file() for p in jars):
        parser.error("Supply both runnable package paths")
    package_hashes = [jar_digest(p) for p in jars]
    fixture = runpy.run_path(str(Path(__file__).with_name("conditional-trans-row-workers.py")))
    env = dict(os.environ, OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2")
    with tempfile.TemporaryDirectory(prefix="gpu-eqtl-cache-benchmark-") as temp:
        stage = Path(temp)
        samples = fixture["generate"](stage, args.copies, args.rows)
        commands = [fixture["analysis_command"](stage, args.java, ["-jar", str(p)], 2, args.backend) for p in jars]
        cis, cis_audit, _, _, _ = fixture["fit"](commands[0], stage, "cis", 1, ["--conditional-cis"], env)
        mode = ["--conditional-trans", "--cis-conditioning", "unique", "--conditional-cis-results", str(cis)]
        expected = None
        for setting, budget in enumerate(args.cache_mib):
            timings = [[], []]
            observed_cache = None
            order = [0, 1]
            for pair in range(args.pairs):
                order.extend((0, 1) if pair % 2 == 0 else (1, 0))
            for index, version in enumerate(order):
                command = commands[version] + ["--conditional-cache-mb", str(budget), "--profile"]
                profile = {} if version == 1 else None
                _, audit, hashes, seconds, workers = fixture["fit"](
                    command, stage, f"run-{setting}-{index}", 1, mode, env, rotation_cache=profile)
                if profile is not None:
                    total, tile = profile["locus_rows"], profile["block_rows"]
                    retained, limit = profile["retained_rows"], profile["limit_bytes"]
                    capacity = min(total, limit // (8 * samples))
                    expected_rows = capacity if capacity == total else capacity - capacity % tile
                    if total != args.rows - 16 or tile != 256 or not 0 <= limit <= budget * 1024**2 or retained != expected_rows:
                        raise RuntimeError(f"Candidate cache differs from the requested locus/budget: {profile}")
                    if 0 < retained < total and profile["full_tile_hits"] <= retained // tile:
                        raise RuntimeError(f"The partial cache did not show repeated use: {profile}")
                    if observed_cache is not None and profile != observed_cache:
                        raise RuntimeError("Candidate cache evidence changed between runs")
                    observed_cache = profile
                remaining = float(audit["RemainingMinLog10P"])
                if (workers != 1 or int(audit["N"]) != samples or int(audit["EligibleTransVariants"]) != args.rows - 16
                        or int(audit["Signals"]) < 1 or int(cis_audit["Signals"]) < 1 or audit["CisHits"] != cis_audit["Signals"]
                        or not math.isfinite(remaining) or remaining <= math.log10(5e-8)):
                    raise RuntimeError("Unexpected complete-fit sample, candidate, stopping, worker or signal count")
                if expected is None:
                    expected = hashes
                if hashes != expected:
                    raise RuntimeError("Signal table or conditional audit bytes differ between complete fits")
                if index >= 2:
                    timings[version].append(seconds)
            print(json.dumps(dict(backend=args.backend, cache_mib=budget, samples=samples, trans_rows=args.rows-16,
                                  fixed_cis=int(audit["CisHits"]), selected_trans=int(audit["Signals"]),
                                  result_sha256=expected[0], audit_sha256=expected[1], candidate_cache=observed_cache,
                                  baseline_jar_sha256=package_hashes[0], candidate_jar_sha256=package_hashes[1],
                                  baseline_seconds=timings[0], candidate_seconds=timings[1],
                                  median_speedup=statistics.median(timings[0])/statistics.median(timings[1]))),
                  flush=True)


if __name__ == "__main__":
    main()
