"""Generate reverse complements of genomic DNA sequences."""

from typing import Dict


COMPLEMENT_MAP = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
}


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        sequence: DNA sequence containing A, T, G and C.

    Returns:
        Reverse-complement DNA sequence.

    Raises:
        TypeError: If input is not a string.
        ValueError: If input is empty or contains invalid bases.
    """

    if not isinstance(sequence, str):
        raise TypeError("DNA sequence must be a string.")

    cleaned = "".join(sequence.upper().split())

    if not cleaned:
        raise ValueError("DNA sequence cannot be empty.")

    invalid_bases = sorted(set(cleaned) - set(COMPLEMENT_MAP))

    if invalid_bases:
        raise ValueError(
            f"Invalid DNA bases found: {invalid_bases}"
        )

    complemented = "".join(
        COMPLEMENT_MAP[base] for base in cleaned
    )

    return complemented[::-1]


def get_both_strands(sequence: str) -> Dict[str, str]:
    """Return the forward and reverse-complement DNA strands."""

    if not isinstance(sequence, str):
        raise TypeError("DNA sequence must be a string.")

    forward = "".join(sequence.upper().split())

    if not forward:
        raise ValueError("DNA sequence cannot be empty.")

    invalid_bases = sorted(set(forward) - set(COMPLEMENT_MAP))

    if invalid_bases:
        raise ValueError(
            f"Invalid DNA bases found: {invalid_bases}"
        )

    return {
        "forward_strand": forward,
        "reverse_complement": reverse_complement(forward),
    }


if __name__ == "__main__":
    sample_sequence = "ATGCCGTA"

    print("Original:", sample_sequence)
    print("Reverse complement:", reverse_complement(sample_sequence))
    print("Both strands:", get_both_strands(sample_sequence))
