
"""Calculate nucleotide statistics for CRISPR DNA sequences."""

from typing import Dict


def calculate_sequence_statistics(sequence: str) -> Dict:
    """Calculate nucleotide composition and GC content.

    Args:
        sequence: A DNA sequence containing A, T, G and C.

    Returns:
        Dictionary containing sequence length, nucleotide counts,
        nucleotide percentages, and GC content.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    cleaned_sequence = "".join(sequence.upper().split())

    if not cleaned_sequence:
        raise ValueError("Sequence cannot be empty.")

    valid_bases = {"A", "T", "G", "C"}

    invalid_bases = sorted(set(cleaned_sequence) - valid_bases)

    if invalid_bases:
        raise ValueError(
            f"Invalid DNA bases found: {invalid_bases}"
        )

    sequence_length = len(cleaned_sequence)

    nucleotide_counts = {
        base: cleaned_sequence.count(base)
        for base in sorted(valid_bases)
    }

    nucleotide_percentages = {
        base: round((count / sequence_length) * 100, 2)
        for base, count in nucleotide_counts.items()
    }

    gc_count = nucleotide_counts["G"] + nucleotide_counts["C"]
    gc_content = (gc_count / sequence_length) * 100

    return {
        "sequence_length": sequence_length,
        "nucleotide_counts": nucleotide_counts,
        "nucleotide_percentages": nucleotide_percentages,
        "gc_content": round(gc_content, 2),
        "gc_count": gc_count,
    }


if __name__ == "__main__":
    sample_sequence = "ATGCGCATTA"

    statistics = calculate_sequence_statistics(sample_sequence)

    for key, value in statistics.items():
        print(f"{key}: {value}")
