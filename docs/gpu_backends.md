# GPU backends

[`backend/accel`](../src/backend/accel.nim) provides the kernel launches,
memory operations and reductions. Select a backend with `-d:Backend=...` in
`nimargs`; the default is CPU. Every kernel launches through `onGpu`,
`onGpuNowait` or `onGpuQueue`; [Writing GPU kernels](gpu_kernels.md) says
how kernel code is written: what a kernel may name and call, sums, the
queue, and the CPU backend.

| Backend | Compiler | Kernel execution | IPC between GPUs on one host |
|---|---|---|---|
| CPU | Host compiler | The body in the host threads | None (QMP messages) |
| OpenMP | oneAPI icx | `target teams distribute parallel for` | Level Zero |
| SYCL | oneAPI icpx | `parallel_for` over an `nd_range` | Level Zero |
| CUDA | clang or nvcc | Device lambdas in `qexFor` | CUDA IPC |
| HIP | amdclang | Device lambdas in `qexFor` | HIP IPC |

## Kernel calls and synchronization

Place launches inside procs. Kernel bodies can use templates, which
expand in place, and procs that compile for the device. Captured pointers
refer to device storage. Keep their allocations alive until all kernels
and exchanges using them have completed.

CUDA and HIP require device annotations. The `gpuInline` and `gpuCall`
pragmas in [`base/basicOps`](../src/base/basicOps.nim) supply `QEX_HD`,
which expands to `__host__ __device__` in device compilation. A host/device
proc must also be valid device code: host globals and CPU SIMD types do
not belong in its body.

| Proc mark | OpenMP / SYCL kernels | CUDA / HIP kernels | Inlining |
|---|---|---|---|
| Template | Yes | Yes | Expansion in Nim |
| `{.inline.}` | Yes | No | Compiler decides |
| `{.alwaysInline.}` | Yes | No | Required |
| `{.gpuInline.}` | Yes | Yes | Required |
| `{.gpuCall.}` | Yes | Yes | Compiler decides |

OpenMP and SYCL need callable definitions in the generated C/C++ file;
Nim places inline procs in each file that uses them. Use `gpuInline` for
small arithmetic helpers and `gpuCall` for larger helpers such as RNG
draws. `alwaysInline` is suitable for host SIMD wrappers. A kernel copies
the bodies of unmarked procs into itself (`inlineProcs` of
`base/metaUtils`) and calls the marked ones.

`onGpu` keeps the device copies of host objects in the table of
[`backend/gpumem`](../src/backend/gpumem.nim), keyed by host address. Use
it from the main thread, outside `threads:`; table operations elsewhere
abort. The entries of Field storage leave the table with their owners. A
seq whose flags skip copies (`gpuFlagsIncl`, `gpuFlagsExcl`) must stay
alive and in place while they do, or its entry must be freed with
`freeGpuMem`. A `HaloLayout` whose read only tables were uploaded stays
alive until `freeGpuMem` of it. A `GpuSum` owns its device block.

`onGpu` completes its kernel before returning; `onGpuQueue` queues it and
`gpuWaitAsync` waits for the queued kernels. With OpenMP offload an `onGpu`
kernel waits for the queue first ([the queue](gpu_kernels.md#the-queue)).

`gpuMemCpyToCpuAsync` queues a copy to pinned host memory
(`gpuMallocHost`) after the kernels already submitted; `gpuWaitAsync`
waits for it too. The reads of the device sums use it, so a sum costs one
wait. OpenMP offload completes the copy at the call. On MI300X a
synchronous copy after a kernel costs 10.6 us for any size up to 49 kB; a
queued copy costs 2.9 us up to 16384 bytes (`gpuCopyFast` of the HIP
backend) and 8.2 us from 16400 bytes on, and a copy that starts off a 64
byte boundary of the device buffer costs 3 us more. On PVC with SYCL the
queued copy costs 2.7 us at 8 kB and 5.1 us at 98 kB, without a step.
`backend/examples/besum` measures these parts.

With the CPU backend every launch completes on return: outside a
`threads:` block it opens one, inside one every thread of the team calls
it. `gpuWaitAsync` is a no-op, device allocations are host allocations, and
every halo message uses QMP.

## Halo exchange

[`GpuHaloEx`](../src/comms/halogpu.nim) owns gather maps, buffers and
communication handles. `pack` queues stores into send slots. `start`
waits for the producing kernels before starting messages; `wait` completes
the exchange before its receive data is consumed. With no messages,
`wait(sync=true)` still waits for queued kernels.

For peers on the same host, IPC maps the receiving GPU's memory into the
sender. Kernels store boundary values there directly; QMP messages signal
completion. Other messages carry device buffers through QMP and require
GPU-aware MPI. `haloIpc=false` (`-ipc:0` in the programs) uses that message
path for peers on the same host as well.

The send slots of the messages come first, and `pack` and `start` take them
alone with `spMsg` and the slots stored into peers with `spPeer`.
`GpuGauge.update` packs and starts the messages first, so that they travel
while the kernels store into the peers; `haloEarly=false` (`-hearly:0`)
packs and starts all slots at once.

The exchange of thin links, `newGpuGauge(lo, su3 = true)`, carries rows 0 and
1 of each link, 12 reals, and the receiver rebuilds row 2 as
conj(row 0 x row 1). `upload` checks the links, and until the next upload
whole links go if one is off SU(3) by more than 1e-12, as after a hot start
or a single precision file. `haloReals=18` (`-hreals:18`) always exchanges
whole links.

Launchers put consecutive ranks on a node. The rank index counts the rank
grid along t first, so those ranks are neighbors in t. `-rankblock:b0,b1,b2,b3`
makes each block of that shape in the rank grid a run of consecutive ranks:
with 4 GPUs per node and N nodes, `-rank_geom:1.1.4.N -rankblock:1,1,4,1`
gives a node one t slab with its ranks side by side in z, and the nodes
exchange the small t faces. `GpuGauge.echoHalo` prints the MB a rank sends
per exchange in messages and into peers.

Ranks sharing an exchange must agree on the sequence of sends and receives.
Finish pending kernels and messages before reusing or freeing their buffers.

`newGpuHaloEx(..., sites = true)` keeps the halo as sites in the layout of a
field where kernels compute on SIMD vectors (the CPU backend): the halo
sites with a received lane, whole. Their lanes that copy sites of the same
rank are send slots, and `wait` copies the received lanes in. A halo site
whose lanes all copy the same rank is left out; kernels read those sites
with their lanes swapped. `haloSites` and `haloSource` give the positions.

## Staggered operator and storage

[`StagGpu`](../src/physics/stagGpu.nim) implements the four-dimensional
staggered operator with three colors. It owns links, neighbor maps, halo
exchanges and solver scratch. Construct it from phased gauge fields with
compatible layouts. `upload` and `download` require vector fields with
matching layout, SIMD width and scalar precision.

A site `k` and real component `c` have vector offset
`(k div V)*(6*V) + c*V + k mod V`. Even sites precede odd sites. The
`solveEE` field interface uploads and downloads only the even part.
The pointer interface to `solveM` requires storage for all `6*n` reals of
the solution, even when the source is restricted to even sites.

The pointer interface takes device memory, as `gpuMalloc` gives it: with
the CPU backend that is host memory aligned to 64 bytes, which the kernels
read as SIMD vectors. One thread calls the operators and solvers, outside
`threads:` blocks.

`solveM` source and destination device buffers are disjoint from each other
and from the operator's work vectors. An instance's scratch and exchanges serve one
solve at a time. Copies of a `StagGpu` share its allocations; release the
owner with `free` once pending work has completed. Construct with
`batch=true` for calls containing several systems.

### Link representation

`newStagGpu(g, T, reals=stagReals, fwd=-1, ...)` selects storage from the requested
format and the gauge. Its `nl` field gives the actual number of stored
reals per link.

| Reals | Link condition | Stored data and reconstruction |
|---|---|---|
| 18 | General 3x3 complex matrix | All entries |
| 12 | `U = s W`, `W` in SU(3), `s = ±1` | First two rows; row 2 is `s conj(row 0 × row 1)` |
| 14 | Unitary 3x3 matrix | First two rows and `det U`; row 2 is `det U conj(row 0 × row 1)` |

A request for 12 reals falls back to 14 when the sign representation is
insufficient, then to 18 when determinant reconstruction is insufficient.
A request for 14 falls back to 18. The construction checks the third row
at relative norm tolerance 1e-12 across all ranks.

`stagReals` is the compressed form to ask for: 12 on a device, 14 with the
CPU backend. There the hops of 14 and 18 reals compute on SIMD vectors and
the hop of 12 reals lane by lane, since the lanes of a vector share a
neighbor table and have no sign of their own. With 16 lanes on AVX, 8
threads, the hop of 14 reals takes 0.85 (16^4) and 0.92 (32^4) of the time
of the native operator with its 18 reals, and 1.2 times at 8^4, where the
links stay in cache.

Both forward and backward caches store links in forward orientation.
A backward hop takes the adjoint of the reconstructed forward matrix;
independently compressing its adjoint would define a different operator.
With `fwd=1`, only forward links are stored, and backward hops fetch the
neighbor's link. `fwd=0` stores both caches. Automatic selection (`-1`)
uses forward storage when both caches would exceed 128 MiB, and always with
the CPU backend, where the second cache costs a third more memory traffic.

Compressed FP32 links have two optional reconstruction modes:

- `reconFma=true` (`-reconFma:1`) uses explicit FP32 fused multiply-add
  operations for the cross product and complex determinant factor.
- `recon64=true` (`-recon64:1`) reads FP32 entries, reconstructs in FP64,
  and rounds the result to FP32 before the matrix-vector product. It takes
  precedence over `reconFma`.

Both default to false. Reconstruction changes arithmetic, not storage
precision. Scalar and batched hops use the same matrix for local and halo
links. These options do not affect FP64 operators or 18-real links.

`setLinks` updates caches from a `GpuGauge` and `stagSigns`; it preserves
the selected format and geometry. The gauge must satisfy that format's
link condition, including SU(3) for 12-real storage before the signs.
Mixed solves require both precision objects to represent the same current
gauge; update both after changing the links.

### Equation and stopping contract

With `M = m + D/2` and `A = 4m² - D_eo D_oe`, FP64 and mixed GPU solves
start from zero and require:

- `solveEE`: `||b_e - A x_e||² <= r2req ||b_e||²`.
- `solveM`: `||b - M x||² <= r2req ||b||²`. Unless `full=true`, the odd
  source is taken as zero and is not read. The output includes both parities.

For a nonzero mass `solveM` uses the even system

```text
q   = 4m b_e - 2 D_eo b_o
A x_e = q
x_o = b_o/m - D_oe x_e/(2m)
```

In exact arithmetic, the full residual is `(q-Ax_e)/(4m)` on even sites
and zero on odd sites. The full solve uses its absolute target
`stop = r2req ||original source||²`. For each correction source `b`,
the even CG target is
`16m² (stop-||b_o||²)` when `||b_o||² <= stop/2`, otherwise
`0.99 * 16m² * stop`. The latter leaves a margin for reconstruction.

With `m = 0` these equations divide by the mass. `solveM` then takes a
source on the even sites, and stops with an error for a nonzero odd source.
It solves as `solveReconR` of `stag.solve` and `stagForceSolve` of
`hmcAction` do:

```text
A y_e = 4 b_e
x_o = -D_oe y_e/2
```

`x_o` is the odd part of `M^-1 b`, whose even part is zero. `x_e` holds
`y_e = 4 A^-1 b_e`, the limit of `x_e/m`, which the fermion force of
`hmcActionGpu` takes. These are the equations above, and their CG target,
with 1 for the `m` of `q` and `x_o` (`oddMass`): the system with the mass
1 on the odd rows, `D_eo x_o/2 = b_e` and `x_o + D_oe x_e/2 = 0`, whose
residual `solveM` checks and records. On the even sites it is
`b_e - A y_e/4`, the residual of `solveEE`. `applyMfull(d, x, m, mo)`
applies that operator.

Convergence is decided by the residual recomputed with the precise
operator. A trial correction replaces the accepted solution only if it
reduces that residual or meets the target. A failed mixed correction
retries in FP64 on the device; a non-improving FP64 correction ends the
solve. All attempts share `maxits`. The returned statistics report the
accepted solution's actual residual, including when the target cannot be
reached. A zero source returns zero with no CG iterations and relative
residual zero.

Full solves check both parities after reconstruction and refine the full
equation. This matters at small mass: the even residual has arithmetic
error of order `epsilon * ||A|| * ||x_e||`, amplified by `1/(4m)` in the
reconstructed full solution. A small correction `M y = b-Mx` has a smaller
rounding error than further refinement of the large `x_e` alone.
Reconstruction may also make progress without a CG iteration.

`SolverParams` accumulates calls and iteration counts. Its `r2` statistic
uses relative **squared** residuals; `reliable` counts inner reliable
updates separately from outer refinement checks. The precise operator is
the one defined by the stored links, including any link reconstruction.
The FP32-only `solveEE` overload recomputes residuals in FP32 and stops
when a restart no longer improves them.

### CG modes and communication

With an FP32 inner operator, `gpuCg` selects:

| `gpuCg` | Inner iteration | Partial solution | Batch scheduling |
|---|---|---|---|
| 0 (default) | Chronopoulos–Gear, one global reduction per step | FP32 | Refill completed slots |
| 1 | Conventional CG with reliable residual updates | `gpuAcc64` selects FP32/FP64 | Complete groups of up to `nBatch` |
| 2 | Chronopoulos–Gear | `gpuAcc64` selects FP32/FP64 | Refill completed slots |

The residual, direction and stencil vectors are FP32 in mixed solves;
dot products use FP64 products and reductions. Mode 2 with `gpuAcc64=1`
uses FP64 alpha for correction accumulation while keeping the recurrence
in FP32. A nonpositive curvature ends an inner correction so the outer
solve can check its result and recover.

The one-reduction recurrence uses `w = A r` and

```text
gamma = r.r; delta = w.r
beta  = gamma/gamma_previous
alpha = gamma/(delta - beta*gamma/alpha_previous)
p = r + beta*p; v = w + beta*v
x += alpha*p; r -= alpha*v
```

The first step has `beta=0`, `alpha=gamma/delta`. Each rank updates halo
copies of `r` and `v` by the same formulas. The first hop of the next
`A r` therefore reuses those halo copies; exchange of `w` overlaps the
global reduction. `hopSplit` (`-split`) controls overlap of the second
hop's local work with the first hop's halo exchange: `1` always splits,
`0` does not, and `-1` splits when the second hop receives some neighbors
by message instead of IPC: from another node, with `-ipc:0`, or on the CPU
backend.

`nBatch` is a compile-time integer, default 3. Batched hops share each
loaded link across systems. Each system has its own residual history and
iteration budget. A failed mixed system uses the separate scalar FP64
workspace for recovery. `StagGpu.fixed` selects how the CG adds its dot
products: site values in a fixed order (`sumFixed`), or exact sums
(`SumX`). A run repeats bit for bit with either. The programs expose this
as `-fixed`.

`SumX` ([`backend/accel`](../src/backend/accel.nim)) adds every term to
integer words with atomic adds. A double is `m 2^(e-1075)` with `m < 2^53`;
its bits go as two pieces below `2^52` to rows of weight
`2^(52 row - 1074)`, `row = (e-1) div 52`. Integer adds commute, so the
words hold the exact sum whatever the order of the device threads, and the
host rounds it once. Each sum has `n/64` slots within 64 to 512 (term `i`
adds to slot `i mod s`), at most 256 where the copy of a read with more
would exceed `gpuCopyFast` of the backend (16384 bytes with HIP), and more
when a slot would get over 1024 terms between two reads. A read copies three rows,
those of the terms of the last read, and takes the change of the words
since then. The three rows hold every term from `2^-52` times the largest
term of the last read up to the top of that term's row; a term outside
them marks the read to copy all 41 rows. Zeros and subnormal terms add
nothing.

A kernel with one atomic add per term waits on its slots when it does
little else: at 165888 sites on MI300X the benchmark kernel takes 21 us
longer with 256 slots, and on PVC 74 us longer at 32768 sites with 64
slots. The hop kernels spread their adds over a long kernel. The update
kernels of the reliable CG (`gpuCg` 1 and 2) are short and add a pair of
sums per site.

Batched hops compute each real product with one fused multiply-add
(`fmadd`). `-d:hopFma` does the same in the hops of one system and in the
link product of `forceM`; with links of 18 reals the hop takes 294 instead
of 438 FP64 instructions per site. The double CG of one system then runs
1.5x faster on GB300, where the FP64 rate limits the hop, and slower where
bandwidth limits the hop: 6% on H100, 10% on GH200.

### Reliable updates and controls

Reliable CG periodically accumulates the partial solution into the precise
total and replaces its recursive residual with `b-Ax`. Retaining the
direction projects it orthogonal to this new residual before continuing.
The optional modified beta numerator is `Re(r_new†(r_new-r_old))`, with
`||r_new||²` used if that numerator is negative; both divide by `||r_old||²`.

A recursive residual predicting convergence, the arithmetic limit below,
or a reduction by `Delta` relative to the last precise norm requests a check. A reduction
relative to the largest recursive norm since that check, or reaching
`Period`, also requests an update. Growth counts toward `MaxInc` and
`MaxTotal` only when the recurrence predicted progress: CG residual norms
can increase at ordinary periodic checks.

For an inner source `q`, GPU modes 0 and 2 use the squared stopping target
`max(requested, max(r2in, epsilon(FP32)) * ||q||²)`. Thus `r2in=0` selects
the FP32 epsilon bound, about 1.19e-7. Mode 1 uses
`max(requested, r2in * ||q||²)` and can resolve smaller targets through
reliable updates.

The reliable inner correction also estimates its arithmetic accuracy as

```text
eta = Floor * epsilon(outer precision) * (||q|| + Anorm * ||y||)
Anorm = ||A q|| / ||q||
```

`Anorm` is estimated from the first FP32 operator application, not a
rigorous operator bound. The correction can stop at this estimate once
it improves on its source. GPU norms share existing paired reductions.
The outer solve still enforces the original requested tolerance. A zero
`Floor` disables the estimate. Disabling both `Delta` and `Period` leaves
checks at candidate convergence, the arithmetic estimate, and the GPU
iteration limit.

CPU controls live in `SolverParams.cg`; GPU controls live in the FP32
`StagGpu.ctrl`. Their command-line arguments and defaults are:

| CPU argument | GPU argument | CPU / GPU default | Meaning |
|---|---|---|---|
| `-cpuCg` | `-gpuCg` | -1 / 0 | CPU: automatic, ordinary CG (0), or reliable CG (1); GPU modes above |
| `-cpuDelta` | `-gpuDelta` | 0.01 / 0.1 | Norm reduction factor; 0 disables this trigger |
| `-cpuPeriod` | `-gpuPeriod` | 1000 / 1000 | Maximum iterations between precise updates; 0 disables this trigger |
| `-cpuFloor` | `-gpuFloor` | 1 / 1 | Arithmetic error estimate factor |
| `-cpuAcc64` | `-gpuAcc64` | 0 / 1 | FP64 partial accumulation; reliable CG also widens fused direction arithmetic |
| `-cpuBeta` | `-gpuBeta` | 0 / 1 | Modified beta numerator when enabled |
| `-cpuKeep` | `-gpuKeep` | 1 / 1 | Retain and reorthogonalize the direction |
| `-cpuMaxInc` | `-gpuMaxInc` | 1 / 1 | Allowed consecutive unexpected residual increases |
| `-cpuMaxTotal` | `-gpuMaxTotal` | 10 / 10 | Allowed total unexpected residual increases |
| `-cpuR2in` | `-r2in` | 0 / 1e-6 | Minimum relative squared inner target |

The reliable controls affect GPU mode 1; `gpuAcc64` also affects mode 2.
CPU automatic selection uses reliable CG for `solveReconL`, and ordinary
CG corrections for `solveReconR` and standalone `solveEE`/`solveOO`.
The reconstruction choice follows the current source's parity norms.
CPU mixed precision is enabled with `sloppySolve=1`. GPU mixed precision
uses a separate FP32 operator; the programs expose `-mixed:1`.

## Build configuration

Use [configure](../INSTALL.md#configuration-examples) in a separate build
directory. Each build needs its own `nimcache`. Set `QEX_SOURCE`,
`QMP_PREFIX` and `QIO_PREFIX` to the source directory and library prefixes
for your installation. The examples use x86 hosts and SIMD width 8; layout geometry
must support that width. `-march=native` requires building on the same
CPU architecture as the compute nodes; otherwise name that architecture
explicitly. Static QMP/QIO libraries built without PIE require `-no-pie`
in the link flags.

### OpenMP, Intel PVC

Use MPI wrappers for icx/icpx and the oneAPI runtime:

```sh
"$QEX_SOURCE/configure" \
  qmpdir:"$QMP_PREFIX" qiodir:"$QIO_PREFIX" \
  cctype:clang cc:mpicc cpp:mpicxx \
  cflagsspeed:"-O3 -march=native" cppflagsspeed:"-O3 -march=native" \
  ldflags:"-g -O3 -Xs '-device pvc' -ftarget-register-alloc-mode=pvc:large -ldl" \
  ldppflags:"-g -O3 -Xs '-device pvc' -ftarget-register-alloc-mode=pvc:large -ldl" \
  env:"OMPFLAG=-fiopenmp -fopenmp-targets=spir64_gen" \
  simd:auto vlen:8 nimargs:'@["-d:Backend=OpenMP"]'
```

Device compilation occurs at link time and needs the optimization flag
there as well. `-ftarget-register-alloc-mode=pvc:auto` permits the compiler
to select 128 or 256 registers per kernel.

### SYCL, Intel PVC

```sh
"$QEX_SOURCE/configure" \
  qmpdir:"$QMP_PREFIX" qiodir:"$QIO_PREFIX" \
  cctype:clang ccdef:cpp cc:mpicc cpp:mpicxx \
  cflagsspeed:"-O3 -march=native" cppflagsspeed:"-O3 -march=native" \
  cppflagsalways:"-g -fsycl -fsycl-targets=spir64_gen" \
  ldppflags:"-g -O3 -fsycl -fsycl-targets=spir64_gen -Xsycl-target-backend '-device pvc' -ftarget-register-alloc-mode=pvc:large -ldl" \
  env:"OMPFLAG=-fiopenmp" env:"IGC_DisableRecompilation=1" \
  simd:auto vlen:8 nimargs:'@["-d:Backend=SYCL"]'
```

The C++ MPI wrapper must invoke icpx.

`IGC_DisableRecompilation=1` makes the device compiler (IGC) keep its
first attempt for every kernel. The `env:` entries reach the environment
of the C++ compiler and the linker, and with `spir64_gen` the linker runs
IGC. By default IGC compiles a kernel a second time when its first attempt
spills, this time with loops kept and arrays in memory, and takes the
attempt with less spill. icpx compiles SYCL device code without unrolling
loops, so the matrix temporaries of QEX's operators reach IGC as arrays
indexed in loops, and the second attempt keeps them in private memory.
On PVC a link update with QEX's `expAH` in field code took 12 times the
time of the same kernel with the variable (92 KB of private memory per
hardware thread). With the variable one 16^4 trajectory of
`staghmcgpu_sh` took 0.4% longer, within the spread of three runs:
`actionA` and `plaqs` took 0.86 and 0.88 of their time, HYP's `reunit`
1.26. A build without `-fsycl-targets` carries SPIR-V, which IGC compiles
when the program runs: set the variable in the run environment there.
OpenMP offload builds for Intel GPUs go through the same compiler, and the
variable acts on them in the same way. They do not need it on PVC: without
it only `actionA`, `plaqs` and `reunit` of the GPU HMC programs take IGC's
second attempt, and a trajectory of `staghmcgpu_sh` at 24^4 and 32^4 takes
the same time within 0.1% with and without the variable; the OpenMP
example above sets none. `reunit` takes 1.00 of the time of its array
kernel at 32^4 without the variable and 0.89 with it.

### CUDA with clang

Set `CUDA_HOME` to a toolkit supported by clang and `GPU_ARCH` to the
device architecture, such as `sm_90` for H100 or `sm_100` for B200. These
wrapper settings use OpenMPI; MPICH uses `MPICH_CC` and `MPICH_CXX`.

```sh
"$QEX_SOURCE/configure" \
  qmpdir:"$QMP_PREFIX" qiodir:"$QIO_PREFIX" \
  cctype:clang ccdef:cpp cc:mpicc cpp:mpicxx \
  env:"OMPI_CC=clang" env:"OMPI_CXX=clang++" \
  cflagsspeed:"-O3 -march=native" cppflagsspeed:"-O3 -march=native" \
  cppflagsalways:"-g -x cuda --cuda-gpu-arch=$GPU_ARCH --cuda-path=$CUDA_HOME -Xarch_device -mllvm=-disable-machine-sink" \
  ldppflags:"-g -L$CUDA_HOME/lib64 -Wl,-rpath,$CUDA_HOME/lib64 -lcudart -ldl" \
  env:"STATIC_UNROLL=1" simd:"SSE,AVX,AVX512" vlen:8 nimargs:'@["-d:Backend=CUDA"]'
```

`backend/cuda/nimbase.h` supplies `QEX_HD` and `qexFor`. The device flag
`-disable-machine-sink` works with the `[[clang::always_inline]]` call in
`qexFor`: together they keep batched-hop arithmetic near its loads and
limit register spills. To link where the NVIDIA driver is unavailable,
add `-L$CUDA_HOME/lib64/stubs`; the driver is required at runtime.

`STATIC_UNROLL=1` makes Nim unroll QEX's matrix loops (`forO`). Without
it clang keeps those loops as loops in field code, with the matrix
temporaries on the stack: 288 to 1008 B per thread in the field kernels of
`befield2`. nvcc unrolls them by itself. Time of the field kernels of
`befield2` over the time of their array kernels at 32^4 on H100:

| Kernel | clang | clang, `STATIC_UNROLL=1` | nvcc |
|---|---|---|---|
| products of links | 2.41 to 3.38 | 1.00 to 1.02 | 1.00 to 1.02 |
| `expAH` against the polynomial of the array kernel | 3.92 | 1.14 | 1.00 |
| `projectTAH` | 1.15 to 1.55 | 0.61 to 0.85 | 0.69 to 0.71 |

The kernels written on arrays, those of the staggered solver, have the
same machine code with and without the setting. With `STATIC_UNROLL=1` the
build raises the iteration limit of Nim's VM from 10^7 to 10^9, which
`inlineProcs` needs for the copies of large kernels ("interpretation
requires too many iterations" below it). The setting unrolls host code
too: on a GB300 node (Grace host, clang 23) the Nim phase of `tongpu` took
175 s against 28 s, and the build of `tsu3` 444 s against 58 s, most of it
the C++ compile of unrolled host code. The Nim phase of `staghmcgpu_sh`
took 341 s and 6.0 GB with the setting, against 200 s and 5.0 GB with nvcc,
one build at a time on an H100 node of JLSE (Xeon 8468).

### CUDA with nvcc

[`build/nvcc.sh`](../build/nvcc.sh) translates Nim's clang command line to
nvcc for files containing kernels and uses `QEX_HOSTCXX` for other files.
Set `CUDA_HOME`, `GPU_ARCH` and the MPI installation prefix `MPI_HOME`.
Use a host compiler supported by the CUDA toolkit.

```sh
"$QEX_SOURCE/configure" \
  qmpdir:"$QMP_PREFIX" qiodir:"$QIO_PREFIX" \
  cctype:clang ccdef:cpp cc:mpicc cpp:"$QEX_SOURCE/build/nvcc.sh" \
  env:"OMPI_CC=gcc" env:"OMPI_CXX=g++" env:"QEX_HOSTCXX=g++" \
  env:"CUDA_HOME=$CUDA_HOME" env:"CPATH=$MPI_HOME/include" \
  cflagsspeed:"-O3 -march=native" cppflagsspeed:"-O3 -march=native" \
  cppflagsalways:"-g -x cuda --cuda-gpu-arch=$GPU_ARCH" \
  ldpp:mpicxx \
  ldppflags:"-g -L$CUDA_HOME/lib64 -Wl,-rpath,$CUDA_HOME/lib64 -lcudart -ldl" \
  simd:"SSE,AVX,AVX512" vlen:8 nimargs:'@["-d:Backend=CUDA"]'
```

`CPATH` supplies headers to the host compiler and nvcc's preprocessor;
the MPI wrapper performs the link.

### GB300 and GH200

On the nodes with GB300 and GH200 (Grace hosts) take `simd:""` and
`vlen:8`. The lanes of a site then lie innermost, as on PVC, and a kernel
with one lane per thread loads neighboring lanes. With one lane per site
(`vlen:1`) a thread of a field kernel reads the 144 contiguous bytes of a
link, where an array kernel reads one real. The field statements over all
links (the link copy, zeroing, the momentum step `p -= f`) took 2.2 to 4.6
times the array kernels on GH200 that way, and about 2 times on GB300.

On GH200 a trajectory of `staghmcgpu_sh` at 24^4 in double precision took
0.791 s with `vlen:8` and 1.014 s with `vlen:1`; an update of
`eightFlavorSMGgpu` at 16^3 x 32 took 2.265 and 2.874 s. On GB300 the FP64
rate limits the kernels with products, and the same runs took 3.665 and
3.673 s, 6.985 and 7.062 s. `vlen:16` gives the device times of `vlen:8`
on GB300. The host setup of `staghmcgpu_sh` took 1.12 s with `simd:""` and
8 lanes and 1.36 s with one lane on GB300.

### HIP, AMD MI300X / MI300A

Use MPI wrappers for amdclang/amdclang++ and a ROCm environment:

```sh
"$QEX_SOURCE/configure" \
  qmpdir:"$QMP_PREFIX" qiodir:"$QIO_PREFIX" \
  cctype:clang ccdef:cpp cc:mpicc cpp:mpicxx \
  env:"OMPI_CC=amdclang" env:"OMPI_CXX=amdclang++" \
  cflagsspeed:"-O3 -march=native" cppflagsspeed:"-O3 -march=native" \
  cppflagsalways:"-g -x hip --offload-arch=gfx942" \
  ldppflags:"-g -ldl --hip-link --offload-arch=gfx942" \
  env:"STATIC_UNROLL=1" simd:"SSE,AVX,AVX512" vlen:8 nimargs:'@["-d:Backend=HIP"]'
```

`gfx942` covers both MI300X and MI300A. With `STATIC_UNROLL=1` the build
raises the VM loop limit of Nim for `inlineProcs`, as with clang.
`STATIC_UNROLL=1` unrolls the loops written with `forO`. amdclang keeps a
loop of QEX's maths written as `for i in 0..<n` rolled over a copy of the
matrix in private memory: write loops over matrix indices with `forO`, as
`trace`, `norm2` and `inorm2` of `maths/matrixConcept` are.
`backend/hip/nimbase.h` supplies `QEX_HD`, `qexFor` and the HIP
declarations. Generate C++ for all modules with `ccdef:cpp` so host/device
declarations have compatible linkage.

## Device placement and programs

CUDA, HIP and SYCL choose global rank `myRank mod` the number of visible devices;
OpenMP uses the default device. Set visibility per rank before `qexInit`
when using several nodes or a specific GPU/tile mapping. Bind each rank's
host threads near its GPU. For Intel tiles, visibility can be restricted
with `ZE_AFFINITY_MASK`.

For MPICH on PVC, `MPIR_CVAR_CH4_IPC_GPU_P2P_THRESHOLD=0` permits GPU IPC
for small messages and `MPIR_CVAR_CH4_OFI_ENABLE_HMEM=1` enables the device
buffer path between nodes. Cray MPICH uses `MPICH_GPU_SUPPORT_ENABLED=1`.
Set `OMP_TARGET_OFFLOAD=MANDATORY` for OpenMP device execution. Large local
volumes may need a larger host OpenMP stack, such as `OMP_STACKSIZE=256M`.

| Program | Purpose |
|---|---|
| `backend/examples/bestream` | Device copy, scale, add and triad bandwidth |
| `backend/examples/bestagcg` | Even-system CG throughput; `-nb` selects source count |
| `backend/examples/bestagm` | Complete `M` solves; `-masses`, `-nb`, `-full`, `-mixed`, `-r2req`, `-r2in` |
| `backend/examples/bestagres` | Recursive and recomputed residuals, iteration counts and source/statistics checks |
| `backend/examples/berng`, `bernt` | RNG output and kernel throughput |
| `backend/examples/begauge`, `behyp` | Gauge kernels, RNG fills and HYP of the library against frozen copies of their array kernels, timed in turn, with check lines |
| `examples/staghmcgpu_sh` | Staggered HMC with GPU smearing and force evaluation |
| `prod/lsd/eightFlavorSMGgpu` | GPU eight-flavor production application |

Build `bestagm` with `-d:cpuOnly` for the production CPU variant. Compiling with
`-d:stagWorkCount` enables per-rank stencil-site, launch, CG-start and
reduction counters. Reconstruction with FP64 intermediates still counts
as FP32 stencil work when the fields and matrix-vector products are FP32.

## Timing on devices

Devices hold their power below a limit, and the time of a kernel follows
the state of the device:

| Device | Limit | What it does to the times of a series of calls |
|---|---|---|
| PVC (Sunspot), one tile | 215 W per tile | 265 to 274 W for the first 0.25 to 0.3 s of load after an idle phase: a kernel timed right after host work ran 14 to 17% faster than in a sustained run |
| PVC, two tiles of a card | 500 W per card | both tiles busy draw 157 to 196 W each: HMC trajectories took 1.075 to 1.20 times their time on one busy tile |
| H100 (JLSE) | 700 W | compute heavy kernels reach the cap and the clock dips to 1410 to 1650 MHz for 0.2 to 0.3 s at a time: a block of 10 calls of the HYP force at 32^4 that falls into a dip ran 6 to 9% slower |
| MI300X (JLSE) | 750 W | the cap is reached 0.3 to 0.5 s into a load; single calls vary by up to 40%, and a mean of 10 calls of a 10 ms kernel moves by 10% |
| MI300A (Tuolumne) | 550 W per socket, shared with the CPU cores | the first 0.1 s after host work 3.5 to 6.1% slower; in 24 to 29% of the calls a kernel takes 7 to 30% longer, in blocks of tens of calls |
| GB300, GH200 (JLSE) | 1300 W, 900 W; the runs stayed below them | none: the first calls run as fast as all others |

`backend/examples/begauge` and `behyp` therefore time the two forms of an
operation in turn: both for `-warm` seconds, then `-reps` calls of one
form, of the other, of the first and of the second, with no host work in
between. Quote the mean of the second pass, with both forms in the
sustained state; pass 1 shows whether the warm up was long enough.

On H100 and MI300X take `-reps:50`. On H100 blocks of 50 calls (1.1 s)
average over the dips: the library over the array form of identical code
gave 1.002 to 1.004 for the HYP force at 32^4, and 1.06 to 1.09 with blocks
of 10. On MI300X with `-reps:50` the HYP smear and force of identical code
gave 0.991 to 0.999, the gauge force 1.051 to 1.054 with equal best calls,
and the link update 0.71 and 1.41: compare the best calls there as well.

## Representative PVC performance

Complete `solveM` calls for three full sources on random SU(3) links,
masses 0.05/0.06/0.07, relative squared tolerance 1e-16, 14-real links,
fixed reductions and SIMD width 8. Both reconstruction options are off.
Mode 0 uses `r2in=1e-6`; mode 1 uses `r2in=0` and the reliable defaults above.
Times are medians in milliseconds per three-source call.

Machine configuration: Intel PVC on Sunspot, six GPUs / twelve tiles per
node, Xeon CPU Max 9470C hosts, one rank per tile and eight bound CPU cores
per rank. Compilers are oneAPI 2026.1.0 icx/icpx with MPICH 5.0.0,
`-O3 -march=native` and `-ftarget-register-alloc-mode=pvc:large`.

| Global lattice | Nodes / ranks | Rank geometry | SYCL mode 0 | SYCL mode 1 | OpenMP mode 0 | OpenMP mode 1 |
|---|---|---|---:|---:|---:|---:|
| 16^4 | 1 / 8 | 2x2x2x1 | 82.68 | 101.58 | 86.68 | 104.99 |
| 32^4 | 1 / 8 | 2x2x2x1 | 281.05 | 269.92 | 288.74 | 280.64 |
| 32^4 | 1 / 8 | 1x2x2x2 | 249.68 | 269.15 | 257.70 | 280.90 |
| 48^4 | 1 / 12 | 3x2x2x1 | 632.79 | 586.19 | 638.00 | 600.85 |
| 48^4 | 2 / 24 | 2x2x2x3 | 497.92 | 501.64 | 505.08 | 506.13 |

Local volume and rank geometry affect the cost of reliable updates and
halo exchanges. The `gpuCg` modes make that tradeoff explicit.
