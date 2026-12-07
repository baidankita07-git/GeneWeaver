# GeneWeaver — CUDA Kernel Engine (engine/)

*Owner:* Member 1 (High-Performance Engineering & GPU Optimization)  
*Tech Stack:* Python, NumPy, Numba (@cuda.jit), Nvidia CUDA  

---

## Overview

The engine/ module accelerates CRISPR off-target DNA sequence alignment across massive genomic datasets. Instead of scanning 3.2 billion base pairs sequentially on a CPU, this module compiles custom CUDA kernels via Numba to run millions of base-pair comparisons in parallel across thousands of Nvidia GPU cores—supporting double-stranded (5' -> 3' and 3' -> 5') scanning, canonical SpCas9 NGG PAM filtering, PAM-proximal seed-region risk scoring, and gRNA GC-content stability validation.

---

## Module Structure

* *cpu_baseline.py* — Pure Python reference implementations (cpu_crispr_align and cpu_crispr_align_both_strands) with input validation guards used to establish baseline runtimes and verify 100% GPU parity.
* *gpu_aligner.py* — High-speed Nvidia GPU alignment engine featuring:
  * *Global Memory Kernel (_cuda_global_kernel):* Maps one GPU thread per genome index to evaluate mismatches in parallel.
  * *Shared Memory Kernel (_cuda_shared_kernel):* Loads the target CRISPR guide RNA (gRNA) into ultra-fast on-chip CUDA Shared Memory (cuda.shared.array) to minimize global VRAM latency.

 * *Double-Stranded & Biological Risk Analysis:* Includes reverse_complement_grna(), gpu_crispr_align_both_strands(), canonical SpCas9 NGG PAM filtering (filter_pam_sites()), PAM-proximal seed-region cleavage risk scoring (score_seed_region_risk()), and gRNA GC-content stability calculation (calculate_grna_gc_content()).
  * *Telemetry & Dask Integration:* Provides run_dask_chunk(), get_gpu_stats(), get_optimal_launch_config(), and recommend_chunk_size() to prevent CUDA_OUT_OF_MEMORY errors.
* *benchmark.py* — Single-GPU, multi-scale (100k to 5M base pairs), and double-strand benchmarking suite verifying 100% numerical parity against the CPU baseline.
* *test_engine.py* — Automated unit test suite covering PAM filtering, double-stranded alignment, seed-region risk classification, GC-content stability, report summaries, and validation guards.

---

## Verified Benchmark Performance (Nvidia Tesla T4 GPU)

### 1. Single-GPU Kernel Comparison (2,000,000 Base Pairs)

| Execution Mode | Runtime | Speedup vs. CPU | Accuracy |
| :--- | :--- | :--- | :--- |
| *Pure Python CPU Baseline* | 2.7666 s | 1.0x (Baseline) | Reference |
| *CUDA Global Memory Kernel* | 0.0809 s | 34.2x | 100% Match |
| *CUDA Shared Memory Kernel* | 0.0062 s | *447.4x* | 100% Match |

### 2. Multi-Scale Genome Speedup Analysis (CPU vs. CUDA Shared Memory)

| Genome Size | CPU Runtime | GPU Shared Runtime | Speedup |
| :--- | :--- | :--- | :--- |
| *100,000 bp* | 0.1350 s | 0.0013 s | *106.0x* |
| *1,000,000 bp* | 1.3338 s | 0.0045 s | *296.0x* |
| *5,000,000 bp* | 8.0894 s | 0.0115 s | *703.6x* |

### 3. Distributed Dask + CUDA Pipeline (50,000,000 Base Pairs)
* *Runtime:* 1.0400 seconds across Dask chunks with *zero CUDA_OUT_OF_MEMORY errors*.

---

## Exported Engine API (engine/__init__.py)

* gpu_crispr_align(genome, grna, max_mismatches=3, use_shared_memory=True) — Runs the @cuda.jit sequence aligner with hardware-aware grid/block tuning (get_optimal_launch_config).
* gpu_crispr_align_both_strands(genome, grna, max_mismatches=3, use_shared_memory=True) — Scans both forward (5'->3') and reverse-complement (3'->5') DNA strands.
* reverse_complement_grna(grna) — Vectorized lookup-table generator for reverse-complement uint8 guide RNAs.
* calculate_grna_gc_content(grna) — Computes GC-content percentage and flags optimal 40%–60% binding stability.
* run_dask_chunk(genome_chunk, grna, max_mismatches=3) — Dask-compatible partition worker with automatic CPU fallback.
* count_off_target_hits(results, max_mismatches=3) & extract_hit_indices(results, max_mismatches=3) — Filters out -1 sentinel codes to return valid off-target counts and genomic indices.
* filter_pam_sites(genome, hit_indices, grna_length=20) — Retains only candidate off-targets followed by a canonical SpCas9 NGG PAM motif.
* score_seed_region_risk(genome, grna, hit_indices, seed_length=10) — Classifies off-target cleavage risk (HIGH, MEDIUM, LOW) based on mismatches within the PAM-proximal seed region.
* summarize_off_target_report(genome, alignment_results, grna_length=20, max_mismatches=3) — Returns structured hit counts, active PAM indices, and live GPU telemetry for the Textual TUI dashboard.
* get_gpu_stats() & recommend_chunk_size(safety_factor=0.5) — Monitors free VRAM in megabytes and calculates safe chunk sizes dynamically.
*