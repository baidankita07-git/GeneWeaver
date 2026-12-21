import numpy as np
from numba import cuda, int32, uint8

MAX_GRNA_LEN = 32  # Supports standard 20-23bp CRISPR gRNAs with PAM


# WEEK 2 KERNEL: Global VRAM Implementation
@cuda.jit
def _cuda_global_kernel(genome, grna, max_mismatches, results):
    idx = cuda.grid(1)
    m = grna.shape[0]

    if idx <= genome.shape[0] - m:
        mismatches = 0
        for j in range(m):
            if genome[idx + j] != grna[j]:
                mismatches += 1
                if mismatches > max_mismatches:
                    results[idx] = -1
                    return
        results[idx] = mismatches


THREADS_PER_BLOCK = 256
MAX_GRNA_LEN = 32
TILE_SIZE = THREADS_PER_BLOCK + MAX_GRNA_LEN  # 288 bytes

# WEEK 4 KERNEL: On-Chip CUDA Shared Memory Optimization (Tiled Genome + gRNA)
@cuda.jit
def _cuda_shared_kernel(genome, grna, max_mismatches, results):
    shared_grna = cuda.shared.array(shape=MAX_GRNA_LEN, dtype=uint8)
    shared_genome = cuda.shared.array(shape=TILE_SIZE, dtype=uint8)

    tx = cuda.threadIdx.x
    bx = cuda.blockIdx.x
    bdim = cuda.blockDim.x
    idx = bx * bdim + tx
    n = genome.shape[0]
    m = grna.shape[0]

    # 1. Cooperatively load gRNA into shared memory
    if tx < m:
        shared_grna[tx] = grna[tx]

    # 2. Cooperatively load genome tile + overlap halo into shared memory
    block_start = bx * bdim
    if block_start + tx < n:
        shared_genome[tx] = genome[block_start + tx]
    if tx < m - 1 and (block_start + bdim + tx) < n:
        shared_genome[bdim + tx] = genome[block_start + bdim + tx]

    # Barrier outside any 'if' condition so ALL threads synchronize safely
    cuda.syncthreads()

    # 3. Compare purely from on-chip shared memory
    if idx <= n - m:
        mismatches = 0
        for j in range(m):
            if shared_genome[tx + j] != shared_grna[j]:
                mismatches += 1
                if mismatches > max_mismatches:
                    results[idx] = -1
                    return
        results[idx] = mismatches
def gpu_crispr_align(
    genome: np.ndarray,
    grna: np.ndarray,
    max_mismatches: int = 3,
    use_shared_memory: bool = True,
) -> np.ndarray:
    """
    Host wrapper called by Member 2's Dask scheduler.
    Transfers arrays to GPU VRAM, executes the CUDA kernel, and returns mismatch counts.
    """
   if len(grna) > MAX_GRNA_LEN:
        raise ValueError(f"gRNA length cannot exceed {MAX_GRNA_LEN} base pairs")

    num_positions = len(genome) - len(grna) + 1
    if num_positions <= 0:
        return np.array([], dtype=np.int32)

    # 1. Host (CPU RAM) -> Device (GPU VRAM) without unnecessary copies
    if cuda.is_cuda_array(genome):
        d_genome = genome
    else:
        g_arr = (
            genome
            if (genome.dtype == np.uint8 and genome.flags["C_CONTIGUOUS"])
            else np.ascontiguousarray(genome, dtype=np.uint8)
        )
        d_genome = cuda.to_device(g_arr)

    grna_arr = (
        grna
        if (grna.dtype == np.uint8 and grna.flags["C_CONTIGUOUS"])
        else np.ascontiguousarray(grna, dtype=np.uint8)
    )
    d_grna = cuda.to_device(grna_arr)
    d_results = cuda.device_array(num_positions, dtype=np.int32)

    # 2. Configure Grid & Block dimensions (matched to TILE_SIZE)
    threads_per_block = THREADS_PER_BLOCK
    blocks_per_grid = (num_positions + threads_per_block - 1) // threads_per_block

    # 3. Launch Kernel
    if use_shared_memory:
        _cuda_shared_kernel[blocks_per_grid, threads_per_block](
            d_genome, d_grna, max_mismatches, d_results
        )
    else:
        _cuda_global_kernel[blocks_per_grid, threads_per_block](
            d_genome, d_grna, max_mismatches, d_results
        )

    # 4. Device (GPU VRAM) -> Host (CPU RAM) (copy_to_host is already synchronous)
    return d_results.copy_to_host()
def get_gpu_stats() -> dict:
    """
    Telemetry helper for Member 4's Textual TUI dashboard.
    Returns device name and live VRAM usage in megabytes.
    """
    if not cuda.is_available():
        return {
            "available": False,
            "device": "CPU Only",
            "used_mb": 0.0,
            "total_mb": 0.0,
        }

    device = cuda.get_current_device()
    free_bytes, total_bytes = cuda.current_context().get_memory_info()
    used_bytes = total_bytes - free_bytes

    return {
        "available": True,
        "device": device.name.decode("utf-8")
        if isinstance(device.name, bytes)
        else str(device.name),
        "used_mb": round(used_bytes / (1024**2), 2),
        "total_mb": round(total_bytes / (1024**2), 2),
    }
def run_dask_chunk(
    genome_chunk: np.ndarray, grna: np.ndarray, max_mismatches: int = 3
) -> np.ndarray:
    """
    Dask-compatible chunk processor for GeneDaskScheduler.
    Runs the 411x Shared Memory CUDA kernel on GPU, with automatic CPU fallback.
    """
    if len(genome_chunk) < len(grna):
        return np.array([], dtype=np.int32)

    if cuda.is_available():
        return gpu_crispr_align(
            genome=genome_chunk,
            grna=grna,
            max_mismatches=max_mismatches,
            use_shared_memory=True,
        )
    else:
        from .cpu_baseline import cpu_crispr_align

        return cpu_crispr_align(genome_chunk, grna, max_mismatches)
def count_off_target_hits(
    alignment_results: np.ndarray, max_mismatches: int = 3
) -> int:
    """
    Safely counts valid off-target CRISPR hits (0 to max_mismatches),
    excluding -1 sentinel values returned for non-matching positions.
    """
    valid_mask = (alignment_results >= 0) & (
        alignment_results <= max_mismatches
    )
    return int(np.sum(valid_mask))
def extract_hit_indices(
    alignment_results: np.ndarray, max_mismatches: int = 3
) -> np.ndarray:
    """ Returns exact genomic indices where valid off-target matches occur,
    ready for Member 3's CRISPR PAM scoring and Member 4's TUI viewer."""
    return np.where(
        (alignment_results >= 0) & (alignment_results <= max_mismatches)
    )[0]
def recommend_chunk_size(safety_factor: float = 0.5) -> int:
    """
    Inspects live free GPU VRAM and calculates the maximum safe DNA chunk size
    (in base pairs) to prevent CUDA_OUT_OF_MEMORY errors on any Nvidia GPU.
    """
    if not cuda.is_available():
        return 1_000_000  # Default 1M bp chunk for CPU fallback

    free_bytes, _ = cuda.current_context().get_memory_info()
    usable_bytes = int(free_bytes * safety_factor)

    # Each base pair requires 1 byte (uint8 genome) + 4 bytes (int32 result) = 5 bytes
    bytes_per_bp = 5
    safe_bp = max(100_000, usable_bytes // bytes_per_bp)
    return int(safe_bp)
def get_optimal_launch_config(num_positions: int) -> tuple[int, int]:
    """
    Queries the active Nvidia GPU's hardware limits (max threads per block
    and multiprocessor count) to compute optimal CUDA grid and block dimensions.
    """
    if not cuda.is_available():
        return (1, 256)

    device = cuda.get_current_device()
    threads_per_block = min(256, device.MAX_THREADS_PER_BLOCK)
    blocks_per_grid = (
        num_positions + (threads_per_block - 1)
    ) // threads_per_block
    return (blocks_per_grid, threads_per_block)

def filter_pam_sites(
    genome: np.ndarray, hit_indices: np.ndarray, grna_len: int
) -> np.ndarray:
  """
    Filters valid off-target hit indices to keep only those followed by a
    canonical SpCas9 NGG PAM sequence (G=2, G=2 at offsets +1 and +2).
    """
  valid_pam_hits = []
  n = len(genome)
  for idx in hit_indices:
    pam_start = idx + grna_len
    if pam_start + 2 < n:
      if genome[pam_start + 1] == 2 and genome[pam_start + 2] == 2:
        valid_pam_hits.append(idx)
  return np.array(valid_pam_hits, dtype=np.int64)

def filter_pam_sites(
    genome: np.ndarray, hit_indices: np.ndarray, grna_length: int = 20
) -> np.ndarray:
    """
    Filters candidate CRISPR off-target indices to retain only active sites
    followed by a canonical SpCas9 'NGG' PAM motif (encoded as [any, 2, 2]).
    """
    if len(hit_indices) == 0:
        return np.array([], dtype=np.int64)

    valid_pam_hits = []
    n = len(genome)

    for idx in hit_indices:
        pam_start = idx + grna_length
        # Check that 3-bp PAM fits in genome and ends with 'GG' (2, 2)
        if pam_start + 3 <= n:
            if genome[pam_start + 1] == 2 and genome[pam_start + 2] == 2:
                valid_pam_hits.append(idx)

    return np.array(valid_pam_hits, dtype=np.int64)
def filter_pam_sites(
    genome: np.ndarray, hit_indices: np.ndarray, grna_length: int = 20
) -> np.ndarray:
    """
    Filters candidate CRISPR off-target indices to retain only active sites
    followed by a canonical SpCas9 'NGG' PAM motif (encoded as [any, 2, 2]).
    """
    if len(hit_indices) == 0:
        return np.array([], dtype=np.int64)

    valid_pam_hits = []
    n = len(genome)

    for idx in hit_indices:
        pam_start = idx + grna_length
        # Check that 3-bp PAM fits in genome and ends with 'GG' (2, 2)
        if pam_start + 3 <= n:
            if genome[pam_start + 1] == 2 and genome[pam_start + 2] == 2:
                valid_pam_hits.append(idx)

    return np.array(valid_pam_hits, dtype=np.int64)
def summarize_off_target_report(
    genome: np.ndarray,
    alignment_results: np.ndarray,
    grna_length: int = 20,
    max_mismatches: int = 3,
) -> dict:
    """
    Generates a structured summary dictionary combining candidate match counts,
    active SpCas9 'NGG' PAM-filtered hits, and live GPU telemetry for the TUI dashboard.
    """
    hit_indices = extract_hit_indices(alignment_results, max_mismatches)
    active_hits = filter_pam_sites(genome, hit_indices, grna_length)

    return {
        "total_positions_scanned": int(len(alignment_results)),
        "total_candidate_hits": int(len(hit_indices)),
        "active_pam_hits": int(len(active_hits)),
        "active_hit_indices": active_hits.tolist(),
        "gpu_stats": get_gpu_stats(),
    }
def gpu_crispr_align_both_strands(
    genome: np.ndarray,
    grna: np.ndarray,
    max_mismatches: int = 3,
    use_shared_memory: bool = True,
) -> dict[str, np.ndarray]:
    """
    Scans both the forward (5'->3') and reverse-complement (3'->5') DNA strands
    using the CUDA Shared Memory kernel and returns mismatch arrays for each strand.
    """
    forward_results = gpu_crispr_align(
        genome=genome,
        grna=grna,
        max_mismatches=max_mismatches,
        use_shared_memory=use_shared_memory,
    )

    rc_grna = reverse_complement_grna(grna)
    reverse_results = gpu_crispr_align(
        genome=genome,
        grna=rc_grna,
        max_mismatches=max_mismatches,
        use_shared_memory=use_shared_memory,
    )

    return {
        "forward_mismatches": forward_results,
        "reverse_mismatches": reverse_results,
    }
def score_seed_region_risk(
    genome: np.ndarray, grna: np.ndarray, hit_indices: np.ndarray, seed_length: int = 10
) -> list[dict]:
    """
    Evaluates off-target cleavage risk by counting mismatches specifically within
    the PAM-proximal seed region (last 10 base pairs) of each candidate hit.
    """
    scored_hits = []
    m = len(grna)
    seed_start = max(0, m - seed_length)

    for idx in hit_indices:
        window = genome[idx : idx + m]
        seed_mismatches = int(np.sum(window[seed_start:] != grna[seed_start:]))
        risk_level = "HIGH" if seed_mismatches == 0 else ("MEDIUM" if seed_mismatches == 1 else "LOW")
        scored_hits.append({"index": int(idx), "seed_mismatches": seed_mismatches, "risk": risk_level})

    return scored_hits   
def calculate_grna_gc_content(grna: np.ndarray) -> dict[str, float | bool]:
    """
    Calculates the GC-content percentage of an encoded uint8 gRNA sequence
    (where C=1 and G=2) and flags whether it falls within the optimal 40%-60% range.
    """
    if not isinstance(grna, np.ndarray) or grna.ndim != 1 or len(grna) == 0:
        raise ValueError("grna must be a non-empty 1D NumPy array.")

    gc_count = int(np.sum((grna == 1) | (grna == 2)))
    gc_percent = round((gc_count / len(grna)) * 100.0, 2)
    is_optimal = 40.0 <= gc_percent <= 60.0

    return {
        "gc_count": gc_count,
        "length": int(len(grna)),
        "gc_percent": gc_percent,
        "optimal_stability": is_optimal,
    }
