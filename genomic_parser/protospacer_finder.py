"""Find PAM-associated CRISPR protospacers on both DNA strands."""

from typing import Dict, List

from crispr_scoring.reverse_complement import reverse_complement


def find_protospacers(
    sequence: str,
    guide_length: int = 20,
    pam_pattern: str = "NGG",
) -> List[Dict]:
    """
    Find protospacer sequences immediately before PAM sites.

    Coordinates are zero-based and end-exclusive relative to
    the original forward DNA sequence.

    Both strands are scanned in their 5' to 3' orientation.
    """

    if not isinstance(sequence, str):
        raise TypeError("sequence must be a string")

    if not isinstance(guide_length, int) or isinstance(guide_length, bool):
        raise TypeError("guide_length must be an integer")

    if guide_length <= 0:
        raise ValueError("guide_length must be greater than zero")

    if not isinstance(pam_pattern, str):
        raise TypeError("pam_pattern must be a string")

    dna = "".join(sequence.upper().split())
    pattern = "".join(pam_pattern.upper().split())

    if not dna:
        raise ValueError("DNA sequence cannot be empty")

    if not pattern:
        raise ValueError("PAM pattern cannot be empty")

    valid_bases = {"A", "T", "G", "C"}

    if set(dna) - valid_bases:
        raise ValueError("DNA sequence contains invalid bases")

    if set(pattern) - (valid_bases | {"N"}):
        raise ValueError("PAM pattern may contain only A, T, G, C, and N")

    reverse_dna = reverse_complement(dna)

    results = []

    strands = [
        ("forward", dna),
        ("reverse", reverse_dna),
    ]

    for strand_name, strand_sequence in strands:

        required_length = guide_length + len(pattern)

        for start in range(
            len(strand_sequence) - required_length + 1
        ):
            protospacer = strand_sequence[
                start:start + guide_length
            ]

            pam_start = start + guide_length

            pam = strand_sequence[
                pam_start:pam_start + len(pattern)
            ]

            is_valid_pam = all(
                expected == "N" or expected == actual
                for actual, expected in zip(pam, pattern)
            )

            if not is_valid_pam:
                continue

            protospacer_end = start + guide_length
            pam_end = pam_start + len(pattern)

            if strand_name == "forward":
                genomic_start = start
                genomic_end = protospacer_end

                genomic_pam_start = pam_start
                genomic_pam_end = pam_end

            else:
                genomic_start = len(dna) - protospacer_end
                genomic_end = len(dna) - start

                genomic_pam_start = len(dna) - pam_end
                genomic_pam_end = len(dna) - pam_start

            results.append({
                "protospacer": protospacer,
                "pam_sequence": pam,
                "strand": strand_name,
                "start": genomic_start,
                "end": genomic_end,
                "pam_start": genomic_pam_start,
                "pam_end": genomic_pam_end,
                "length": guide_length,
            })

    return sorted(
        results,
        key=lambda item: (item["start"], item["strand"])
    )


if __name__ == "__main__":
    sample_dna = "ATGCCAGGTTACCATGACTG"

    candidates = find_protospacers(
        sample_dna,
        guide_length=4,
        pam_pattern="NGG",
    )

    for candidate in candidates:
        print(candidate)
