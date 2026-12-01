
"""Integrate genomic parsing and CRISPR scoring modules."""

from typing import Dict, List

from genomic_parser.sequence_cleaner import clean_dna_sequence
from crispr_scoring.guide_handler import process_guide_sequence
from crispr_scoring.mismatch_detector import detect_mismatches
from crispr_scoring.position_scorer import score_mismatches
from crispr_scoring.pam_scorer import calculate_pam_aware_score
from crispr_scoring.off_target_ranker import rank_off_target_sites


def analyze_genomic_targets(
    guide_sequence: str,
    genomic_records: List[Dict],
    pam_pattern: str = "NGG",
    pam_proximal_weight: float = 2.0,
    pam_distal_weight: float = 1.0,
) -> List[Dict]:
    """Analyze genomic records and rank candidate target windows.

    Each record must contain:
        id: Sequence identifier.
        sequence: Genomic DNA sequence.

    Note:
        This initial pipeline evaluates equal-length windows and assumes
        each window is already oriented in the guide's comparison direction.
        PAM positions and reverse-strand scanning are not inferred here.
    """

    guide_info = process_guide_sequence(guide_sequence)
    guide = guide_info["guide_sequence"]
    guide_length = guide_info["length"]

    if not isinstance(genomic_records, list):
        raise TypeError("Genomic records must be provided as a list.")

    candidates = []

    for record in genomic_records:
        if not isinstance(record, dict):
            raise TypeError("Each genomic record must be a dictionary.")

        if "id" not in record or "sequence" not in record:
            raise ValueError("Each record must contain id and sequence.")

        sequence_id = record["id"]
        sequence = clean_dna_sequence(record["sequence"])

        if not isinstance(sequence, str):
            raise TypeError("Cleaned genomic sequence must be a string.")

        sequence = sequence.upper()

        if set(sequence) - {"A", "T", "G", "C"}:
            raise ValueError(
                f"Record {sequence_id} contains invalid DNA characters."
            )

        # Slide a window of guide length across the genome.
        for start in range(0, len(sequence) - guide_length + 1):
            target = sequence[start:start + guide_length]

            mismatch_result = detect_mismatches(guide, target)

            position_result = score_mismatches(
                mismatch_result["mismatch_positions"],
                guide_length=guide_length,
                pam_proximal_weight=pam_proximal_weight,
                pam_distal_weight=pam_distal_weight,
            )

            # This initial integration accepts the PAM immediately after
            # the target window on the forward strand.
            pam_start = start + guide_length
            pam_end = pam_start + len(pam_pattern)

            pam_sequence = sequence[pam_start:pam_end]

            if len(pam_sequence) != len(pam_pattern):
                continue

            pam_result = calculate_pam_aware_score(
                mismatch_score=position_result["total_penalty"],
                pam_sequence=pam_sequence,
                pam_pattern=pam_pattern,
            )

            candidates.append({
                "site_id": f"{sequence_id}:{start}",
                "sequence_id": sequence_id,
                "start": start,
                "end": start + guide_length,
                "target_sequence": target,
                "mismatch_count": mismatch_result["mismatch_count"],
                "mismatches": mismatch_result["mismatch_positions"],
                "mismatch_score": position_result["total_penalty"],
                "pam_sequence": pam_sequence,
                "pam_valid": pam_result["pam_valid"],
                "total_score": pam_result["total_score"],
            })

    return rank_off_target_sites(candidates)
