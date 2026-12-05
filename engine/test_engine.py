import numpy as np
from engine.cpu_baseline import cpu_crispr_align
from engine.gpu_aligner import (
    count_off_target_hits,
    extract_hit_indices,
    filter_pam_sites,
    gpu_crispr_align,
    recommend_chunk_size,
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

    active_pam_hits = filter_pam_sites(genome, hits, grna_length=4)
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


if _name_ == "_main_":
    test_engine_helpers()
    test_validation_guards()
def test_reverse_complement_and_double_strand():
    from engine.gpu_aligner import reverse_complement_grna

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

    assert list(extract_hit_indices(fwd_res, max_mismatches=0)) == [0]
    assert list(extract_hit_indices(rev_res, max_mismatches=0)) == [6]
    print("Double-stranded reverse-complement tests passed!")
def test_gc_content_and_cpu_double_strand():
    from engine.cpu_baseline import cpu_crispr_align_both_strands
    from engine.gpu_aligner import calculate_grna_gc_content

    # 10-bp gRNA with 5 GC bases (C=1, G=2) -> 50.0% GC (optimal)
    grna = np.array([0, 1, 2, 3, 1, 2, 0, 3, 1, 0], dtype=np.uint8)
    gc_stats = calculate_grna_gc_content(grna)
    assert gc_stats["gc_percent"] == 50.0
    assert gc_stats["optimal_stability"] is True

    # Verify double-strand CPU aligner detects forward match at index 0
    genome = np.concatenate([grna, np.array([3, 3, 3, 3], dtype=np.uint8)])
    both = cpu_crispr_align_both_strands(genome, grna, max_mismatches=0)
    assert both["forward_mismatches"][0] == 0
    print("GC-content stability and CPU double-strand tests passed!")