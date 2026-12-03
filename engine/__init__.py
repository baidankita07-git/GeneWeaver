
try:
    from .cpu_baseline import cpu_crispr_align, cpu_crispr_align_both_strands
    from .gpu_aligner import (
        count_off_target_hits,
        extract_hit_indices,
        filter_pam_sites,
        get_gpu_stats,
        get_optimal_launch_config,
        gpu_crispr_align,
        gpu_crispr_align_both_strands,
        recommend_chunk_size,
        reverse_complement_grna,
        run_dask_chunk,
        score_seed_region_risk,
        summarize_off_target_report,
    )
except ImportError:
    from cpu_baseline import cpu_crispr_align, cpu_crispr_align_both_strands
    from gpu_aligner import (
        count_off_target_hits,
        extract_hit_indices,
        filter_pam_sites,
        get_gpu_stats,
        get_optimal_launch_config,
        gpu_crispr_align,
        gpu_crispr_align_both_strands,
        recommend_chunk_size,
        reverse_complement_grna,
        run_dask_chunk,
        score_seed_region_risk,
        summarize_off_target_report,
    )

_all_ = [
    "cpu_crispr_align",
    "cpu_crispr_align_both_strands",
    "gpu_crispr_align",
    "gpu_crispr_align_both_strands",
    "reverse_complement_grna",
    "run_dask_chunk",
    "get_gpu_stats",
    "get_optimal_launch_config",
    "count_off_target_hits",
    "extract_hit_indices",
    "filter_pam_sites",
    "score_seed_region_risk",
    "summarize_off_target_report",
    "recommend_chunk_size",
]