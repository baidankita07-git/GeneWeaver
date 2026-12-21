import numpy as np
from numba import cuda
from engine.cpu_baseline import cpu_crispr_align, cpu_crispr_align_both_strands
from engine.gpu_aligner import (
    calculate_grna_gc_content,
    count_off_target_hits,
    extract_hit_indices,
    filter_pam_sites,
    gpu_crispr_align,
    gpu_crispr_align_both_strands,
    recommend_chunk_size,
    reverse_complement_grna,
    score_seed_region_risk,
    summarize_off_target_report,
)
def test_engine_helpers():
    # Encode: A=0, C=1, G=2, T=3
    # Index 0 has match [0, 1, 2, 3] followed by 'AGG' [0, 2, 2] -> Valid PAM!
    # Index 7 has match [0, 1, 2, 3] followed by 'ACT' [0, 1, 3] -> Invalid PAM!
    genome = np.array([0, 1, 2, 3, 0, 2, 2, 0, 1, 2, 3, 0, 1, 3], dtype=np.uint8)
    grna = np.array([0, 1, 2, 3], dtype=np.uint8)
    res = cpu_crispr_align(genome, grna, max_mismatches=0)

    assert count_off_target_hits(res, max_mismatches=0) == 2
    hits = extract_hit_indices(res, max_mismatches=0)
    assert list(hits) == [0, 7]

    active_pam_hits = filter_pam_sites(genome, hits, grna_length=4, strand="forward")
    assert list(active_pam_hits) == [0]
    assert recommend_chunk_size() >= 100_000

    # Verify structured report summary for Member 4's TUI dashboard
    report = summarize_off_target_report(genome, res, grna_length=4, max_mismatches=0)
    assert report["total_candidate_hits"] == 2
    assert report["active_pam_hits"] == 1
    assert report["active_hit_indices"] == [0]
    print("All engine, PAM filter, and report summary tests passed!")


def test_validation_guards():
    valid_genome = np.array([0, 1, 2, 3, 0], dtype=np.uint8)
    empty_grna = np.array([], dtype=np.uint8)

    try:
        gpu_crispr_align(valid_genome, empty_grna)
        assert False, "Expected ValueError for empty gRNA"
    except ValueError:
        pass

    try:
        cpu_crispr_align(valid_genome, np.array([0, 1], dtype=np.uint8), max_mismatches=-1)
        assert False, "Expected ValueError for negative max_mismatches"
    except ValueError:
        pass

    print("All input validation guard tests passed!")


def test_reverse_complement_and_double_strand():
    # Forward gRNA: A C G T [0, 1, 2, 3]
    # Reverse complement: A C G T -> complement [3, 2, 1, 0] -> reversed [0, 1, 2, 3]
    grna = np.array([0, 0, 1, 2], dtype=np.uint8)  # AACG
    rc = reverse_complement_grna(grna)
    # Complement of AACG is TTGC [3, 3, 2, 1] -> reversed is CGTT [1, 2, 3, 3]
    assert list(rc) == [1, 2, 3, 3]

    # Genome contains forward match at index 0 and reverse-complement match at index 6
    genome = np.array([0, 0, 1, 2, 0, 0, 1, 2, 3, 3], dtype=np.uint8)
    fwd_res = cpu_crispr_align(genome, grna, max_mismatches=0)
    rev_res = cpu_crispr_align(genome, rc, max_mismatches=0)

    assert list(extract_hit_indices(fwd_res, max_mismatches=0)) == [0, 4]
    assert list(extract_hit_indices(rev_res, max_mismatches=0)) == [6]
    print("Double-stranded reverse-complement tests passed!")


def test_gc_content_and_double_strand_risk():
    # 10-bp gRNA with 5 GC bases (C=1, G=2) -> 50.0% GC (optimal)
    grna = np.array([0, 1, 2, 3, 1, 2, 0, 3, 1, 0], dtype=np.uint8)
    gc_stats = calculate_grna_gc_content(grna)
    assert gc_stats["gc_percent"] == 50.0
    assert gc_stats["is_optimal"] is True

    # Verify CPU and GPU double-strand aligners detect forward match at index 0
    genome = np.concatenate([grna, np.array([0, 2, 2, 3], dtype=np.uint8)])  # + AGG PAM
    cpu_both = cpu_crispr_align_both_strands(genome, grna, max_mismatches=0)
    assert cpu_both["forward_mismatches"][0] == 0

    gpu_both = gpu_crispr_align_both_strands(genome, grna, max_mismatches=0)
    assert gpu_both["forward_mismatches"][0] == 0

    if cuda.is_available():
        gpu_both = gpu_crispr_align_both_strands(genome, grna, max_mismatches=0)
        assert gpu_both["forward_mismatches"][0] == 0
    else:
        print("CUDA GPU not detected locally; skipping hardware kernel check.")

    # Verify seed-region risk scoring (0 seed mismatches -> HIGH risk)
    risks = score_seed_region_risk(genome, grna, np.array([0]), seed_length=5, strand="forward")
    assert len(risks) == 1
    assert risks[0]["risk"] == "HIGH"
    print("GC-content, double-strand, and seed-risk tests passed!")


if __name__ == "__main__":
    test_engine_helpers()
    test_validation_guards()
    test_reverse_complement_and_double_strand()
    test_gc_content_and_double_strand_risk()
