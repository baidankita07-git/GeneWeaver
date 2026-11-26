class GCContentAnalyzer:

    def calculate_gc(self, sequence):
        sequence = sequence.upper()

        if not sequence:
            return 0.0

        gc_count = sequence.count('G') + sequence.count('C')
        return (gc_count / len(sequence)) * 100

    def classify(self, gc_percentage):
        if gc_percentage < 30:
            return "Low GC Content"
        elif gc_percentage <= 60:
            return "Moderate GC Content"
        else:
            return "High GC Content"

    def analyze(self, sequence):
        gc = self.calculate_gc(sequence)

        return {
            "sequence_length": len(sequence),
            "gc_percentage": round(gc, 2),
            "classification": self.classify(gc)
        }