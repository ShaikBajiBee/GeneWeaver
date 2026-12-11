"""
GeneWeaver CRISPR Alignment Engine.
Provides PAM-guided sgRNA target discovery, bit-parallel (and optional CuPy GPU-accelerated)
guide-to-genome alignment, mismatch/seed off-target scoring, and Cas9/Cas12a cut-site mapping.
"""

import time
from typing import Any, Dict, List, Optional
from analyzer import SequenceError, clean_sequence, reverse_complement

try:
    import cupy as cp  # type: ignore
    _CUPY_AVAILABLE = cp.cuda.runtime.getDeviceCount() > 0
except Exception:
    cp = None
    _CUPY_AVAILABLE = False

try:
    import numpy as np  # type: ignore
    _NUMPY_AVAILABLE = True
except Exception:
    np = None
    _NUMPY_AVAILABLE = False


IUPAC_BASES: Dict[str, set] = {
    "A": {"A"},
    "T": {"T"},
    "G": {"G"},
    "C": {"C"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "T", "G", "C"},
}

BASE_TO_2BIT: Dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}

CAS_SYSTEMS: Dict[str, Dict[str, Any]] = {
    "SpCas9": {
        "pam": "NGG",
        "pam_side": "3prime",
        "guide_len": 20,
        "cut_offset_from_pam": -3,
        "description": "Streptococcus pyogenes Cas9 (5'-NGG-3' PAM)",
    },
    "SaCas9": {
        "pam": "NNGRRT",
        "pam_side": "3prime",
        "guide_len": 21,
        "cut_offset_from_pam": -3,
        "description": "Staphylococcus aureus Cas9 (5'-NNGRRT-3' PAM)",
    },
    "Cas12a": {
        "pam": "TTTV",
        "pam_side": "5prime",
        "guide_len": 23,
        "cut_offset_from_pam": 18,
        "description": "Lachnospiraceae Cas12a / Cpf1 (5'-TTTV-3' PAM)",
    },
}


def get_acceleration_status() -> Dict[str, Any]:
    """Report active execution backend (CuPy CUDA GPU, NumPy vectorized CPU, or bit-parallel CPU)."""
    if _CUPY_AVAILABLE and cp is not None:
        try:
            props = cp.cuda.runtime.getDeviceProperties(0)
            device_name = props.get("name", b"CUDA GPU")
            if isinstance(device_name, bytes):
                device_name = device_name.decode("utf-8", errors="ignore")
            return {
                "gpu_available": True,
                "backend": "cupy-gpu",
                "device": device_name,
            }
        except Exception:
            pass

    if _NUMPY_AVAILABLE:
        return {
            "gpu_available": False,
            "backend": "numpy-cpu (gpu-ready)",
            "device": "CPU Vectorized Fallback",
        }

    return {
        "gpu_available": False,
        "backend": "bitparallel-cpu (gpu-ready)",
        "device": "CPU 2-Bit Bit-Parallel Engine",
    }


def _matches_iupac(segment: str, pattern: str) -> bool:
    """Return True if DNA segment matches an IUPAC motif pattern."""
    if len(segment) != len(pattern):
        return False
    return all(base in IUPAC_BASES[code] for base, code in zip(segment, pattern))


def _encode_2bit(seq: str) -> int:
    """Pack a DNA string into a 2-bit-per-base integer for fast XOR alignment."""
    code = 0
    for base in seq:
        code = (code << 2) | BASE_TO_2BIT[base]
    return code


def _count_2bit_mismatches(code_a: int, code_b: int, length: int) -> int:
    """Count mismatched bases between two 2-bit-encoded sequences using bitwise XOR."""
    diff = code_a ^ code_b
    if diff == 0:
        return 0
    # Collapse each 2-bit lane (01, 10, or 11 -> 01) into a single set bit per base
    odd_bits = 0
    for i in range(length):
        pair = (diff >> (2 * i)) & 0b11
        if pair:
            odd_bits += 1
    return odd_bits


def _batch_mismatch_counts(
    guide: str,
    candidates: List[str],
    backend: str,
) -> List[int]:
    """Compute mismatch counts across candidate protospacers using the active backend."""
    if not candidates:
        return []

    guide_len = len(guide)
    if backend == "cupy-gpu" and cp is not None:
        guide_arr = cp.asarray([BASE_TO_2BIT[b] for b in guide], dtype=cp.uint8)
        cand_matrix = cp.asarray(
            [[BASE_TO_2BIT[b] for b in seq] for seq in candidates],
            dtype=cp.uint8,
        )
        mismatches = cp.sum(cand_matrix != guide_arr, axis=1)
        return [int(x) for x in mismatches.get().tolist()]

    if _NUMPY_AVAILABLE and np is not None:
        guide_arr = np.asarray([BASE_TO_2BIT[b] for b in guide], dtype=np.uint8)
        cand_matrix = np.asarray(
            [[BASE_TO_2BIT[b] for b in seq] for seq in candidates],
            dtype=np.uint8,
        )
        return [int(x) for x in np.sum(cand_matrix != guide_arr, axis=1).tolist()]

    guide_code = _encode_2bit(guide)
    return [
        _count_2bit_mismatches(guide_code, _encode_2bit(seq), guide_len)
        for seq in candidates
    ]


def _score_sgrna_efficiency(protospacer: str, pam_side: str) -> float:
    """Heuristic on-target sgRNA efficiency score (0-100)."""
    length = len(protospacer)
    if length == 0:
        return 0.0

    gc_pct = ((protospacer.count("G") + protospacer.count("C")) / length) * 100.0
    score = 75.0

    # Penalize deviation from ideal 40-60% GC content
    if gc_pct < 40.0:
        score -= (40.0 - gc_pct) * 1.1
    elif gc_pct > 60.0:
        score -= (gc_pct - 60.0) * 1.1
    else:
        score += 10.0

    # Poly-T acts as an RNA Pol III terminator signal
    if "TTTT" in protospacer:
        score -= 25.0

    # Seed preference near PAM
    if pam_side == "3prime":
        if protospacer[-1] == "G":
            score += 8.0
        elif protospacer[-1] == "T":
            score -= 5.0
    else:
        if protospacer[0] == "G":
            score += 6.0

    return round(max(5.0, min(100.0, score)), 1)


def _extract_pam_candidates(
    seq: str,
    cas_system: str,
    protospacer_len: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Extract all valid PAM-adjacent protospacer windows on both + and - strands."""
    if cas_system not in CAS_SYSTEMS:
        valid = ", ".join(CAS_SYSTEMS.keys())
        raise SequenceError(f"Unsupported Cas system '{cas_system}'. Choose from: {valid}.")

    spec = CAS_SYSTEMS[cas_system]
    pam_pattern = spec["pam"]
    pam_len = len(pam_pattern)
    pam_side = spec["pam_side"]
    guide_len = protospacer_len or spec["guide_len"]
    cut_offset = spec["cut_offset_from_pam"]

    seq_len = len(seq)
    rev_seq = reverse_complement(seq)
    candidates: List[Dict[str, Any]] = []

    strands = [("+", seq), ("-", rev_seq)]
    for strand, strand_seq in strands:
        for i in range(0, seq_len - pam_len + 1):
            pam_seq = strand_seq[i : i + pam_len]
            if not _matches_iupac(pam_seq, pam_pattern):
                continue

            if pam_side == "3prime":
                p_start = i - guide_len
                p_end = i
                if p_start < 0:
                    continue
                protospacer = strand_seq[p_start:p_end]
                cut_local = i + cut_offset
                full_start_local = p_start
                full_end_local = i + pam_len
            else:
                p_start = i + pam_len
                p_end = p_start + guide_len
                if p_end > seq_len:
                    continue
                protospacer = strand_seq[p_start:p_end]
                cut_local = p_start + cut_offset
                full_start_local = i
                full_end_local = p_end

            if strand == "+":
                genomic_start = full_start_local + 1
                genomic_end = full_end_local
                genomic_cut = max(1, min(seq_len, cut_local + 1))
            else:
                genomic_start = seq_len - full_end_local + 1
                genomic_end = seq_len - full_start_local
                genomic_cut = max(1, min(seq_len, seq_len - cut_local))

            candidates.append({
                "strand": strand,
                "protospacer": protospacer,
                "pam": pam_seq,
                "start": genomic_start,
                "end": genomic_end,
                "cut_site": genomic_cut,
            })

    return candidates


def scan_crispr_targets(
    raw_sequence: str,
    cas_system: str = "SpCas9",
) -> Dict[str, Any]:
    """Scan a DNA sequence for CRISPR PAM sites and rank candidate sgRNAs."""
    t0 = time.perf_counter()
    seq = clean_sequence(raw_sequence)
    accel = get_acceleration_status()
    spec = CAS_SYSTEMS.get(cas_system)
    if not spec:
        valid = ", ".join(CAS_SYSTEMS.keys())
        raise SequenceError(f"Unsupported Cas system '{cas_system}'. Choose from: {valid}.")

    raw_hits = _extract_pam_candidates(seq, cas_system)
    targets: List[Dict[str, Any]] = []

    for hit in raw_hits:
        proto = hit["protospacer"]
        gc_pct = round(((proto.count("G") + proto.count("C")) / len(proto)) * 100.0, 1)
        eff_score = _score_sgrna_efficiency(proto, spec["pam_side"])
        targets.append({
            "strand": hit["strand"],
            "start": hit["start"],
            "end": hit["end"],
            "cut_site": hit["cut_site"],
            "protospacer": proto,
            "sgrna": proto.replace("T", "U"),
            "pam": hit["pam"],
            "gc_content": gc_pct,
            "efficiency_score": eff_score,
        })

    targets.sort(key=lambda item: item["efficiency_score"], reverse=True)
    elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 3)

    return {
        "cas_system": cas_system,
        "cas_description": spec["description"],
        "pam_pattern": spec["pam"],
        "guide_length": spec["guide_len"],
        "sequence_length": len(seq),
        "total_targets": len(targets),
        "targets": targets,
        "acceleration": accel,
        "execution_ms": elapsed_ms,
    }


def _score_alignment_specificity(
    mismatch_positions: List[int],
    guide_len: int,
    pam_side: str,
) -> float:
    """
    Compute CFD-inspired off-target specificity score (100 = exact on-target match).
    Seed-region mismatches near the PAM carry stronger penalties than distal mismatches.
    """
    if not mismatch_positions:
        return 100.0

    penalty = 0.0
    for pos in mismatch_positions:
        # Distance from PAM (1 = closest to PAM)
        dist_from_pam = (guide_len - pos + 1) if pam_side == "3prime" else pos
        if dist_from_pam <= 8:
            penalty += 26.0
        elif dist_from_pam <= 14:
            penalty += 15.0
        else:
            penalty += 8.0

    return round(max(1.0, 100.0 - penalty), 1)


def align_sgrna_targets(
    raw_sequence: str,
    guide_raw: str,
    cas_system: str = "SpCas9",
    max_mismatches: int = 4,
) -> Dict[str, Any]:
    """
    Align an sgRNA guide sequence against all PAM-adjacent targets in a DNA sequence
    using bit-parallel / GPU-vectorized mismatch counting and seed-weighted scoring.
    """
    t0 = time.perf_counter()
    seq = clean_sequence(raw_sequence)
    guide_clean = clean_sequence((guide_raw or "").replace("U", "T").replace("u", "t"))

    if len(guide_clean) < 12:
        raise SequenceError("sgRNA guide sequence must be at least 12 nucleotides long.")
    if max_mismatches < 0:
        raise SequenceError("max_mismatches must be 0 or greater.")
    if cas_system not in CAS_SYSTEMS:
        valid = ", ".join(CAS_SYSTEMS.keys())
        raise SequenceError(f"Unsupported Cas system '{cas_system}'. Choose from: {valid}.")

    spec = CAS_SYSTEMS[cas_system]
    accel = get_acceleration_status()
    guide_len = len(guide_clean)

    candidates = _extract_pam_candidates(seq, cas_system, protospacer_len=guide_len)
    proto_list = [c["protospacer"] for c in candidates]
    mm_counts = _batch_mismatch_counts(guide_clean, proto_list, accel["backend"])

    alignments: List[Dict[str, Any]] = []
    on_target_hits = 0
    off_target_hits = 0

    for cand, mm_count in zip(candidates, mm_counts):
        if mm_count > max_mismatches:
            continue

        proto = cand["protospacer"]
        mm_positions = [idx + 1 for idx in range(guide_len) if guide_clean[idx] != proto[idx]]
        match_string = "".join("|" if guide_clean[idx] == proto[idx] else "." for idx in range(guide_len))
        spec_score = _score_alignment_specificity(mm_positions, guide_len, spec["pam_side"])

        if mm_count == 0:
            risk_level = "On-Target"
            on_target_hits += 1
        elif mm_count <= 2:
            risk_level = "High Risk Off-Target"
            off_target_hits += 1
        elif mm_count == 3:
            risk_level = "Moderate Risk Off-Target"
            off_target_hits += 1
        else:
            risk_level = "Low Risk Off-Target"
            off_target_hits += 1

        alignments.append({
            "strand": cand["strand"],
            "start": cand["start"],
            "end": cand["end"],
            "cut_site": cand["cut_site"],
            "target_dna": proto,
            "pam": cand["pam"],
            "mismatches": mm_count,
            "mismatch_positions": mm_positions,
            "match_string": match_string,
            "specificity_score": spec_score,
            "risk_level": risk_level,
        })

    alignments.sort(key=lambda item: (item["mismatches"], -item["specificity_score"]))
    elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 3)

    return {
        "cas_system": cas_system,
        "pam_pattern": spec["pam"],
        "guide_dna": guide_clean,
        "guide_rna": guide_clean.replace("T", "U"),
        "guide_length": guide_len,
        "sequence_length": len(seq),
        "max_mismatches": max_mismatches,
        "candidates_scanned": len(candidates),
        "total_hits": len(alignments),
        "on_target_hits": on_target_hits,
        "off_target_hits": off_target_hits,
        "alignments": alignments,
        "acceleration": accel,
        "execution_ms": elapsed_ms,
    }
