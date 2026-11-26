
class GCContentAnalyzer:
    """
    Analyzes DNA sequences and determines their GC content.

    GC content represents the percentage of Guanine (G)
    and Cytosine (C) bases present in a DNA sequence.
    """

    # Classification thresholds
    LOW_GC_THRESHOLD = 30
    HIGH_GC_THRESHOLD = 60

    # Valid DNA nucleotides
    VALID_BASES = {"A", "T", "G", "C"}

    def __init__(self):
        """Initialize the GC content analyzer."""
        self.analyzed_sequences = 0

    def normalize_sequence(self, sequence):
        """Convert a DNA sequence to uppercase and remove whitespace."""
        if not isinstance(sequence, str):
            raise TypeError("DNA sequence must be a string.")

        return "".join(sequence.upper().split())

    def validate_sequence(self, sequence):
        """Check whether the sequence contains valid DNA nucleotides."""
        if not sequence:
            raise ValueError("DNA sequence cannot be empty.")

        invalid_bases = set(sequence) - self.VALID_BASES

        if invalid_bases:
            raise ValueError(
                f"Invalid DNA nucleotides found: {sorted(invalid_bases)}"
            )

        return True

    def calculate_base_count(self, sequence):
        """Count individual nucleotide occurrences."""
        return {
            "A": sequence.count("A"),
            "T": sequence.count("T"),
            "G": sequence.count("G"),
            "C": sequence.count("C")
        }

    def calculate_gc(self, sequence):
        """Calculate the GC content percentage."""
        normalized = self.normalize_sequence(sequence)
        self.validate_sequence(normalized)

        base_counts = self.calculate_base_count(normalized)

        gc_count = base_counts["G"] + base_counts["C"]
        total_bases = len(normalized)

        return (gc_count / total_bases) * 100

    def classify(self, gc_percentage):
        """Classify DNA sequences based on GC percentage."""
        if gc_percentage < self.LOW_GC_THRESHOLD:
            return "Low GC Content"

        if gc_percentage <= self.HIGH_GC_THRESHOLD:
            return "Moderate GC Content"

        return "High GC Content"

    def analyze(self, sequence):
        """Perform complete GC content analysis."""
        normalized = self.normalize_sequence(sequence)
        self.validate_sequence(normalized)

        base_counts = self.calculate_base_count(normalized)

        total_bases = len(normalized)
        gc_count = base_counts["G"] + base_counts["C"]

        gc_percentage = (gc_count / total_bases) * 100

        self.analyzed_sequences += 1

        return {
            "sequence_length": total_bases,
            "base_counts": base_counts,
            "gc_count": gc_count,
            "gc_percentage": round(gc_percentage, 2),
            "classification": self.classify(gc_percentage),
            "analysis_status": "Successful"
        }

    def get_analysis_count(self):
        """Return the total number of successfully analyzed sequences."""
        return self.analyzed_sequences
