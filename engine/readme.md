## Verified Benchmark Performance (Nvidia Tesla T4 GPU)

| Execution Mode | Genome Size | Runtime | Speedup vs. CPU | Accuracy |
| :--- | :--- | :--- | :--- | :--- |
| **Pure Python CPU Baseline** | 2,000,000 bp | `2.6677 s` | `1.0x` (Baseline) | Reference |
| **CUDA Global Memory Kernel** | 2,000,000 bp | `0.0828 s` | `32.2x` | 100% Match |
| **CUDA Shared Memory Kernel** | 2,000,000 bp | `0.0058 s` | **`462.3x`** | 100% Match |
| **Dask + CUDA Shared Pipeline** | 50,000,000 bp | `1.0400 s` | Scaled Multi-Chunk | Zero OOM Errors |

---

## Exported Engine API (`engine/__init__.py`)

* `gpu_crispr_align(genome, grna, max_mismatches=3, use_shared_memory=True)` — Runs the `@cuda.jit` sequence aligner with automatic GPU hardware block/grid tuning.
* `run_dask_chunk(genome_chunk, grna, max_mismatches=3)` — Dask-compatible partition worker with automatic CPU fallback.
* `count_off_target_hits(results, max_mismatches=3)` & `extract_hit_indices(results, max_mismatches=3)` — Filters out `-1` non-match sentinel codes to return valid off-target counts and indices.
* `filter_pam_sites(genome, hit_indices, grna_length=20)` — Retains only candidate off-targets followed by a canonical SpCas9 `NGG` PAM motif.
* `get_gpu_stats()` & `recommend_chunk_size(safety_factor=0.5)` — Provides live VRAM telemetry for the Textual TUI dashboard and prevents `CUDA_OUT_OF_MEMORY` crashes.
