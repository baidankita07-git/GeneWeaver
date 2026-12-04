
"""Analyze nucleotide complexity in CRISPR target sequences."""

from typing import Dict


def analyze_sequence_complexity(sequence: str) -> Dict:
    """Calculate basic sequence complexity statistics.

    Args:
        sequence: A DNA sequence containing A, T, G and C.

    Returns:
        Dictionary containing GC content, unique bases,
        longest repeated run, homopolymers, and complexity.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    cleaned = "".join(sequence.upper().split())

    if not cleaned:
        raise ValueError("Sequence cannot be empty.")

    valid_bases = {"A", "T", "G", "C"}

    invalid_bases = sorted(set(cleaned) - valid_bases)

    if invalid_bases:
        raise ValueError(
            f"Invalid DNA bases found: {invalid_bases}"
        )

    length = len(cleaned)

    gc_count = cleaned.count("G") + cleaned.count("C")
    gc_content = (gc_count / length) * 100

    unique_bases = sorted(set(cleaned))

    # Find consecutive repeated nucleotide regions.
    homopolymers = []
    longest_run = 1
    current_run = 1
    run_start = 0

    for index in range(1, length):
        if cleaned[index] == cleaned[index - 1]:
            current_run += 1
        else:
            if current_run >= 3:
                homopolymers.append({
                    "base": cleaned[index - 1],
                    "start": run_start,
                    "end": index,
                    "length": current_run,
                })

            longest_run = max(longest_run, current_run)
            current_run = 1
            run_start = index

    # Check the final run.
    if current_run >= 3:
        homopolymers.append({
            "base": cleaned[-1],
            "start": run_start,
            "end": length,
            "length": current_run,
        })

    longest_run = max(longest_run, current_run)

    # Simple classification based on nucleotide diversity.
    if len(unique_bases) == 1:
        complexity = "Very Low"
    elif len(unique_bases) == 2:
        complexity = "Low"
    elif len(unique_bases) == 3:
        complexity = "Moderate"
    else:
        complexity = "High"

    return {
        "sequence_length": length,
        "gc_content": round(gc_content, 2),
        "unique_bases": unique_bases,
        "unique_base_count": len(unique_bases),
        "longest_homopolymer": longest_run,
        "homopolymer_regions": homopolymers,
        "complexity": complexity,
    }


if __name__ == "__main__":
    sample = "AAATGCCCGGTTTTAC"

    result = analyze_sequence_complexity(sample)

    for key, value in result.items():
        print(f"{key}: {value}")
