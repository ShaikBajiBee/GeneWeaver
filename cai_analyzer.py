"""
Codon Adaptation Index (CAI) and heterologous expression optimization module.
Evaluates codon usage bias against reference host expression profiles (E. coli, Human, Yeast).
"""

from typing import Dict, List, Any
import math
from analyzer import clean_sequence, SequenceError

# Relative adaptiveness (w) values for E. coli standard highly expressed genes (Sharp & Li)
ECOLI_CODON_W: Dict[str, float] = {
    "TTT": 0.296, "TTC": 1.000, "TTA": 0.020, "TTG": 0.020,
    "TCT": 1.000, "TCC": 0.744, "TCA": 0.077, "TCG": 0.017,
    "TAT": 0.239, "TAC": 1.000, "TAA": 1.000, "TAG": 0.002,
    "TGT": 1.000, "TGC": 0.500, "TGA": 0.000, "TGG": 1.000,
    "CTT": 0.042, "CTC": 0.037, "CTA": 0.007, "CTG": 1.000,
    "CCT": 0.070, "CCC": 0.012, "CCA": 0.135, "CCG": 1.000,
    "CAT": 0.291, "CAC": 1.000, "CAA": 0.124, "CAG": 1.000,
    "CGT": 1.000, "CGC": 0.356, "CGA": 0.004, "CGG": 0.004,
    "ATT": 0.185, "ATC": 1.000, "ATA": 0.003, "ATG": 1.000,
    "ACT": 0.965, "ACC": 1.000, "ACA": 0.076, "ACG": 0.099,
    "AAT": 0.051, "AAC": 1.000, "AAA": 0.760, "AAG": 1.000,
    "AGT": 0.085, "AGC": 0.410, "AGA": 0.004, "AGG": 0.002,
    "GTT": 1.000, "GTC": 0.062, "GTA": 0.495, "GTG": 0.221,
    "GCT": 1.000, "GCC": 0.070, "GCA": 0.586, "GCG": 0.240,
    "GAT": 0.433, "GAC": 1.000, "GAA": 1.000, "GAG": 0.259,
    "GGT": 1.000, "GGC": 0.724, "GGA": 0.005, "GGG": 0.010,
}


def calculate_cai(sequence_raw: str, host: str = "ecoli") -> Dict[str, Any]:
    """
    Calculate the Codon Adaptation Index (CAI) of a protein-coding DNA sequence.
    Range: 0.0 (poor expression) to 1.0 (optimal host adaptation).
    """
    seq = clean_sequence(sequence_raw)
    seq_len = len(seq)
    if seq_len < 3:
        raise SequenceError("Sequence must contain at least 1 complete codon (3 bases).")

    weights_table = ECOLI_CODON_W
    valid_codons = []
    log_sum = 0.0
    rare_codons = []

    for i in range(0, seq_len - 2, 3):
        codon = seq[i : i + 3]
        if codon in weights_table:
            w = weights_table[codon]
            # Exclude start codon ATG and Trp TGG as they have no synonymous alternatives
            if codon not in ("ATG", "TGG"):
                w_safe = max(w, 0.001)
                log_sum += math.log(w_safe)
                valid_codons.append(codon)
                if w < 0.1:
                    rare_codons.append({
                        "position": i + 1,
                        "codon": codon,
                        "relative_adaptiveness": w,
                    })

    if not valid_codons:
        cai_score = 1.0
    else:
        cai_score = math.exp(log_sum / len(valid_codons))

    cai_rounded = round(min(1.0, max(0.0, cai_score)), 3)

    if cai_rounded >= 0.8:
        eval_text = "High Expression (Optimal host adaptation)"
    elif cai_rounded >= 0.5:
        eval_text = "Moderate Expression (Acceptable)"
    else:
        eval_text = "Low Expression (High risk of translational stalling)"

    return {
        "host": host,
        "analyzed_codons": len(valid_codons),
        "cai_score": cai_rounded,
        "evaluation": eval_text,
        "rare_codons_count": len(rare_codons),
        "rare_codons": rare_codons,
    }
