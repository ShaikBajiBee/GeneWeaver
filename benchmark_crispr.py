#!/usr/bin/env python3
"""
Benchmark utility for GeneWeaver's CRISPR PAM scanning and sgRNA alignment engine.
Measures scan/alignment latency and throughput across synthetic DNA sequence sizes.
"""

import argparse
import json
import random
from typing import Any, Dict, List

from crispr_engine import (
    CAS_SYSTEMS,
    align_sgrna_targets,
    get_acceleration_status,
    scan_crispr_targets,
)


def generate_random_dna(length: int, seed: int = 42) -> str:
    """Generate a deterministic synthetic DNA sequence of the requested length."""
    rng = random.Random(seed)
    return "".join(rng.choices("ATGC", k=length))


def run_benchmark(
    sizes: List[int],
    cas_system: str = "SpCas9",
    max_mismatches: int = 4,
    seed: int = 42,
) -> Dict[str, Any]:
    """Run PAM scan and sgRNA alignment benchmarks across all requested sequence lengths."""
    guide_len = CAS_SYSTEMS[cas_system]["guide_len"]
    guide = ("ATGGCCATTGTAATGGGCCGCTG" * 2)[:guide_len]
    rows: List[Dict[str, Any]] = []

    for size in sizes:
        dna = generate_random_dna(size, seed=seed)
        scan_res = scan_crispr_targets(dna, cas_system=cas_system)
        align_res = align_sgrna_targets(
            dna,
            guide,
            cas_system=cas_system,
            max_mismatches=max_mismatches,
        )
        scan_ms = max(scan_res["execution_ms"], 0.001)
        align_ms = max(align_res["execution_ms"], 0.001)
        rows.append({
            "sequence_length_bp": size,
            "targets_found": scan_res["total_targets"],
            "candidates_scanned": align_res["candidates_scanned"],
            "scan_ms": scan_res["execution_ms"],
            "align_ms": align_res["execution_ms"],
            "scan_kbp_per_sec": round((size / 1000.0) / (scan_ms / 1000.0), 1),
            "align_kbp_per_sec": round((size / 1000.0) / (align_ms / 1000.0), 1),
        })

    return {
        "acceleration": get_acceleration_status(),
        "cas_system": cas_system,
        "max_mismatches": max_mismatches,
        "results": rows,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark GeneWeaver CRISPR alignment engine.")
    parser.add_argument(
        "--sizes",
        type=int,
        nargs="+",
        default=[1000, 10000, 50000],
        help="Sequence lengths (bp) to benchmark (default: 1000 10000 50000).",
    )
    parser.add_argument(
        "--cas",
        choices=list(CAS_SYSTEMS.keys()),
        default="SpCas9",
        help="CRISPR-Cas system to benchmark (default: SpCas9).",
    )
    parser.add_argument(
        "--max-mm",
        type=int,
        default=4,
        help="Maximum mismatches allowed during alignment (default: 4).",
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    parser.add_argument("--json", action="store_true", help="Output benchmark results as JSON.")
    args = parser.parse_args()

    report = run_benchmark(
        sizes=args.sizes,
        cas_system=args.cas,
        max_mismatches=args.max_mm,
        seed=args.seed,
    )

    if args.json:
        print(json.dumps(report, indent=2))
        return

    accel = report["acceleration"]
    print("=" * 76)
    print(f"GENEWEAVER CRISPR BENCHMARK ({report['cas_system']} | Backend: {accel['backend']})")
    print(f"Device: {accel['device']}")
    print("=" * 76)
    print(f"{'Length (bp)':<12} {'Targets':<9} {'Scan (ms)':<11} {'Align (ms)':<11} {'Scan kbp/s':<12} {'Align kbp/s'}")
    print("-" * 76)
    for row in report["results"]:
        print(
            f"{row['sequence_length_bp']:<12} "
            f"{row['targets_found']:<9} "
            f"{row['scan_ms']:<11} "
            f"{row['align_ms']:<11} "
            f"{row['scan_kbp_per_sec']:<12} "
            f"{row['align_kbp_per_sec']}"
        )
    print("=" * 76)


if __name__ == "__main__":
    main()
