# Conversation Notes: MRI Voxel Batches, Python Shims, and Memory Planning

## 1. Problem being discussed

The scenario considered was processing a large MRI volume in batches:

-   **10,000 voxel values per batch**
-   **1,154 batches total**
-   Approximately **11.54 million voxel values** overall
-   An example volume with a similar number of voxels is
    `256 × 256 × 176 = 11,534,336`.

The proposed computation resembles a layered brain-emulator model:

1.  A region receives a batch of voxel values.
2.  The region computes an activation or response pattern.
3.  That response is passed into the next layer or region.
4.  Computation continues through subsequent layers.

The implementation context uses `_numpy_binary_shims.py` and
`scipy_shim_full.py` as pure-Python compatibility layers instead of
relying on normal compiled NumPy/SciPy binaries.

## 2. What the inspected shim code establishes

Two uploaded files were inspected during the discussion:

-   `_numpy_binary_shims.py`
-   `scipy_shim_full.py`

### `_numpy_binary_shims.py`

The implementation stores array values in Python-managed list storage
rather than in a conventional contiguous native numeric buffer.

Relevant implementation details identified during inspection:

-   `ndarray._make` sets internal fields including `_flat`, `_shape`,
    `_dtype`, `_strides`, `_offset`, and `_base`.
-   Values are stored through `_flat`.
-   The `size` property is derived from the shape.
-   `itemsize` and `nbytes` report logical dtype-based sizes. They do
    **not** report the full Python heap cost of the list and its Python
    objects.
-   `_positions()` builds a Python list of positional indices.
-   `_values()` builds another Python list by retrieving values from
    `_flat`.

The practical consequence is that the logical size of an array can
substantially understate its actual process-memory footprint. Python
list references, Python numeric objects, temporary lists, index objects,
and allocator overhead all consume memory.

The implementation does not provide the same native contiguous numeric
storage, SIMD execution, or GIL-releasing behavior expected from
compiled NumPy operations. An `__array_interface__` declaration does not
make the backing list a native contiguous buffer; the inspected
implementation does not provide a PEP-3118 buffer through
`__array_struct__`.

### `scipy_shim_full.py`

The inspected file describes itself as a pure-Python SciPy replacement.
It does not import the real SciPy package; it imports the NumPy shim and
provides compatibility modules and aliases.

This inspection establishes that it is a compatibility shim, not that it
is a complete or performance-equivalent implementation of SciPy. Some
routines or module stubs may be limited or placeholders. Compatibility
should be checked operation by operation before relying on a routine for
numerical results.

## 3. Per-batch memory estimate

A rough 64-bit CPython estimate was discussed for a batch containing
10,000 Python floating-point values.

  Component                                                 Approximate size
  ------------------------------------------------------- ------------------
  10,000 list references, at roughly 8 bytes each                      80 KB
  10,000 Python float objects, at roughly 24 bytes each               240 KB
  List references plus float objects                              **320 KB**

This is a planning estimate, not a measurement on the target phone.
Actual usage varies with Python build, list over-allocation, object
lifetimes, temporary allocations, allocator behavior, and the exact
operations being performed.

The shim's list-building operations can create additional temporary
allocations. A rough estimate discussed for a backing list plus
temporary positional and value lists was approximately **760--800 KB**
for a 10,000-element operation, depending on the operation and object
lifetimes.

For a working computation involving input, activation, output, and
intermediate values, the earlier planning estimates were:

-   **About 1--2 MB** for a relatively simple active batch.
-   **About 2--4 MB** when several intermediate arrays or temporary
    structures are involved.
-   **About 4 MB per active 10,000-value batch** as a conservative
    initial planning allowance.

These figures are approximate. They are not measured peak RSS values,
and they should not be treated as a guaranteed upper bound.

### Important distinction: logical array bytes versus process memory

The shim's `nbytes` value is based on the logical array size and dtype.
It does not include the full Python object overhead. Therefore,
`array.nbytes` alone is not sufficient for estimating the memory
required by these list-backed arrays.

## 4. Total workload versus concurrent workload

The discussion distinguished two different quantities:

-   **Total batches:** 1,154 batches make up the full volume.
-   **Simultaneously active batches:** the number of batches whose data
    and intermediate results are resident or being processed at the same
    time.

Having 1,154 total batches does not mean that all 1,154 must be resident
simultaneously. A program can process batches sequentially or use a
bounded number of concurrent workers, passing each layer's output onward
and releasing intermediates when they are no longer needed.

Using the rough 4 MB planning allowance:

    Active batches   Approximate batch working memory
  ---------------- ----------------------------------
                 1                               4 MB
                 4                              16 MB
                 8                              32 MB
                16                              64 MB
                32                             128 MB
                64                             256 MB
               128                             512 MB
             1,154           4,616 MB (about 4.5 GiB)

This table is simple multiplication of the planning allowance. It is
**not** a benchmark and excludes the Python runtime, model weights, MRI
input storage, queues, operating-system overhead, and other process
memory.

The all-batches figure illustrates why total workload size and
simultaneous residency must not be conflated.

## 5. Can swap make the full workload possible?

The conclusion discussed was conditional:

-   The complete 1,154-batch workload can, in principle, be processed
    without keeping all batches in RAM at once.
-   A bounded working set, streaming between layers, and releasing
    unneeded intermediates can reduce peak memory substantially.
-   Swap can provide additional virtual-memory capacity when the system
    supports and permits it.
-   Swap does not make storage-backed memory equivalent to RAM.

If the program actively and repeatedly accesses pages that have been
swapped out, performance can degrade severely because the system must
move pages between RAM and storage. Swap also does not guarantee that
Android will allow the process to continue running. Android memory
management, process limits, available storage, swap configuration,
memory fragmentation, thermal limits, and I/O throughput can all affect
the outcome.

Accordingly, the discussion did **not** establish that all 1,154 batches
can be computed concurrently on the phone. It established only that the
total workload need not be held in memory all at once and that a
bounded-memory execution design is plausible.

## 6. Device and environment information

The user context available during the discussion identified the target
environment as:

-   Samsung Galaxy A16 5G, model SM-A166U
-   Android 16
-   Termux with an Andronix Ubuntu 22.04 proot environment
-   ARM64 / AArch64

The exact available RAM, configured swap size, storage headroom, and
memory limit applicable to the running process were **not measured or
established** in this discussion. No device benchmark was performed.

Therefore, no exact safe concurrency count or runtime can be claimed
from the information available.

## 7. How to establish actual memory use

A meaningful device test should measure the process while running
representative batches, rather than relying only on nominal array sizes.

Possible measurements, depending on tool availability and permissions,
include:

-   `/proc/self/status`: inspect `VmRSS`, `VmHWM`, and `VmSwap`.
-   `/proc/meminfo`: inspect system memory and swap information.
-   `free -h`: inspect available memory and swap.
-   `swapon --show` or `/proc/swaps`: inspect configured swap.
-   Android `dumpsys meminfo`: inspect Android process memory
    information.

A test should record at least:

1.  Baseline process memory before loading the input.
2.  Peak memory during one representative 10,000-value batch.
3.  Peak memory during the intended number of concurrent batches.
4.  Memory after intermediates are released.
5.  Swap use and runtime as concurrency increases.

The measurements should be repeated for the actual layered computation,
because a small isolated array test may not represent the peak working
set of the full pipeline.

## 8. Practical execution model discussed

A memory-bounded design for the layered computation would generally:

1.  Read or select a 10,000-voxel batch.
2.  Compute the current region's activation.
3.  Pass the response to the next layer or region.
4.  Retain only state needed by later computation.
5.  Release batch-local arrays and temporary objects when no longer
    needed.
6.  Continue with the next batch.
7.  Limit the number of simultaneously active batches to a measured safe
    value.

A bounded queue or streaming pipeline can prevent the program from
accumulating all batch inputs and outputs in memory. The appropriate
concurrency level must be established empirically on the target device.

## 9. Conclusions and limits of what has been established

### Supported by the inspected source files

-   The NumPy shim uses Python list-backed storage.
-   Its reported logical `nbytes` does not account for the full Python
    object-memory footprint.
-   Some operations create additional Python lists for positions and
    values.
-   The SciPy file is a pure-Python compatibility shim, not the compiled
    SciPy implementation.

### Estimates, not measured results

-   Roughly 320 KB for 10,000 Python float objects plus list references.
-   Roughly 760--800 KB for certain backing and temporary list
    structures.
-   Roughly 1--4 MB for a simple-to-moderately complex active batch.
-   Roughly 4 MB per active batch as an initial planning allowance.

**Overall:** The 1,154 batches describe the total volume workload, not a
requirement to keep 1,154 batches active at once. A bounded-memory,
layer-by-layer pipeline is the sensible approach to test. Swap may
extend available virtual memory, but it cannot guarantee concurrent
execution or acceptable performance. Actual concurrency must be
determined from measurements on the device using the real computation.
correct.

**Overall:** The 1,154 batches describe the total volume workload, not a
requirement to keep 1,154 batches active at once. A bounded-memory,
layer-by-layer pipeline is the sensible approach to test. Swap may
extend available virtual memory, but it cannot guarantee concurrent
execution or acceptable performance. Actual concurrency must be
determined from measurements on the device using the real computation.
