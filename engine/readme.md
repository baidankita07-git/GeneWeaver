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