# Writing GPU kernels

A kernel is written once and compiled for the backend chosen with
`-d:Backend=...`: CUDA, HIP, SYCL, OpenMP offload, or the CPU (default). A
binary holds one backend. [GPU backends](gpu_backends.md) covers builds,
devices and the staggered solver; this page covers kernel code. Every
kernel of QEX launches through the construct described here.

## The construct

```nim
import backend/cgfield    # exports backend/accel

proc scale(r, x: Field; a: float) =
  onGpu(r.l):
    for s in gpuSites(r):
      r[s] := a*x[s]
```

| Form | Does |
|---|---|
| `onGpu(n): body` | launches the kernel, waits, copies results back |
| `let fin = onGpuNowait(n): body` | launches; `fin()` waits and copies back |
| `onGpuQueue(n): body` | launches a kernel whose variables stay on the device; `gpuWaitAsync()` waits |

Each form with a count `n` also takes a sub-group size, `onGpu(n, 16):
body`: sub-groups of 16 threads on Intel GPUs, where the compiler chooses
otherwise; the other backends ignore it.

`n` is the thread count of the launch on a device: a number, or a `Layout`
for its number of sites. Without `n` a device runs a default count. The CPU
backend runs the body in the host threads whatever `n` is.

The body is the code of one thread. It runs once in each thread, with
`gpuThreadNum` in `0..<gpuNumThreads`. Loops take their share of the work
through iterators:

- `gpuRange(m)`: the indices of `0..<m` of this thread.
- `for e in f`, `f.even`, `f.odd`, `f.all`: the sites of the field `f` that
  this thread owns (see [Field code](#field-code)).

A device thread gets every `gpuNumThreads`-th index, so neighboring threads
touch neighboring memory, and with as many threads as indices each thread
has one: a loop `for i in gpuRange(n)` over the launch count `n` is
compiled for a device as its one index. A host thread
gets a contiguous share. The result of a kernel must not depend on the
thread count.

A device kernel declares its thread number and count at its start, so
templates, iterators and the procs that a device kernel copies may use
`gpuThreadNum`, `gpuNumThreads` and the iterators; a proc marked
`gpuInline` or `gpuCall` is a function of its own and may not. With the CPU
backend they are `threadNum` and `numThreads` of the host thread.

## Where a launch may stand

- Inside a proc. At the top level of a module, and directly in a `test`
  body of `std/unittest`, Nim emits the pragmas of a device launch at file
  scope of the generated C, where a device compiler stops. This holds for
  tests and benchmark programs too.
- Inside a `threads:` block every thread of the team calls `onGpu`, and so
  every proc that launches a kernel. A device launches the kernel once; the
  CPU backend runs the body in the team, which meets at a barrier after a
  queued kernel.
- The sums of `backend/accel` (`sumFixed`, `gpuSum`, `SumX`) keep host
  state and stop with an error inside a `threads:` block, as the hop and the
  update of StagGpu do.
- Kernels that name a `Field`, a seq, a `Halo`, a `HaloLayout` or a `GpuSum`
  launch outside `threads:` blocks with a GPU backend: their device copies
  live in the table of [`backend/gpumem`](../src/backend/gpumem.nim), which
  belongs to the main thread. Call `siteRed`, `norm2` and `redot` of field
  views, `fill` of a box and the procs of GpuGauge and HypGpu outside
  `threads:` blocks as well.
- With OpenMP offload a kernel launched inside a `threads:` block completes
  at the launch.

## Sites and numbers

A site index has type `SiteV[L]`. `L = siteLanes(V)` of
[`backend/cgfield`](../src/backend/cgfield.nim):

| Build | `L` | A kernel index |
|---|---|---|
| a device backend, any `V` | 1 | one lane of an outer site |
| CPU, `-d:gpuSimd=false` | 1 | one lane, through the views of lanes as on a device |
| CPU, SIMD sites (default) | `V` | a whole SIMD site |

`f[s]` of a `GpuField` takes either and gives a value whose number type is
the scalar type for one lane and the SIMD type for a whole site. Kernel
math written with the QEX types (`Color`, vectors, matrices) and their
operations compiles for both. `gpuType(T)` is the device form of the
element type `T`.

A device kernel reads lanes also with `V = 1`, one lane per site. Every
accessor that chooses between a whole SIMD site and a lane tests

```nim
when V == L and not backendIsGpu:   # a whole SIMD site
```

With `V = 1` on a device the element type of a view is `gpuType`'s array
of one lane, which lacks QEX's operators (`norm2` inside `expAH`, for
one): a test of `V == L` or `V == 1` alone takes the whole site there and
stops the compile.

Kernels on arrays of reals, as those of the staggered operator, take an
element type instead. A kernel index stands for `W = gpuLanes(T, V)` lanes
of an outer site: one on a device, a hardware vector with the CPU backend.
With `E = gpuElem(T, W)` and `VE = V div W`, real `c` of index `k` of a
field with `NC` reals per site is at

    (k div VE)*(NC*VE) + c*VE + k mod VE

of the field memory read as an array of `E`: the layout of the lanes with
`(E, VE)` for `(T, V)`. `gpuTo(E, x)` gives a number, or a value of the
other precision, in `E`. A kernel written over `E` and `VE` is lane code on
a device and SIMD code on the CPU. A table per outer site names the outer
site of the neighbors and the swap of its lanes (`perm`), see `dslash` of
[`physics/stagGpu`](../src/physics/stagGpu.nim). gaugeGpu keeps the
helpers of such kernels on links of 18 reals for StagGpu: `mload`, `mtah`
and `lo18`. `backend/examples/befield2` compares kernels of this kind with
field code.

## Field code

A kernel can be written as field code in a `threads:` block:

```nim
proc update(r, a, b: Field; m: Field2; c: float) =
  onGpu(r.l):
    r := c*a + b
    r += m*a
    r.odd := 0
    for e in r.even:
      r[e] := r[e] - m[e].adj*b[e]
```

- `for e in f` visits the sites of `f` that this thread owns: one lane per
  index on a device, a whole SIMD site with the CPU backend. `f.even`,
  `f.odd` and `f.all` visit the owned sites of those subsets.
- A thread owns the same sites in every loop over a field or its subsets.
  On a device it owns every `gpuNumThreads`-th lane. With the CPU backend it
  owns a block of the even and a block of the odd outer sites, and visits
  them in chunks of 16 outer sites that alternate between the two blocks,
  even first.
- Even site k and odd site k are neighbors, so a kernel that reads
  neighbors finds them in the cache when it comes to them as its own
  sites. The plaquette at 32^4 with the CPU backend took 50.1 ms this way
  and 54.3 ms with one block after the other on a Xeon E5-2687W v2 (8
  threads, 16 lanes); on a Xeon Max 9470C (51 threads, 8 lanes) it took 5.4
  and 12.3 ms. One contiguous share per thread would leave half the threads
  without sites in loops over `f.even` and `f.odd`.
- Statements that read and write the same sites follow each other in one
  kernel without a barrier. A statement that reads other sites written in
  the same kernel, such as neighbors, needs a launch of its own: a device
  has no barrier across a launch.
- `:=`, `+=`, `-=` and `*=` take a field, a subset, or an expression of
  fields and numbers with `+`, `-`, `*`, unary `-` and `adj`. The
  expression is evaluated at each owned site with the operators of the
  site types.
- `f[e]` is the site value of the QEX types; [QEX maths in
  kernels](#qex-maths-in-kernels) lists what kernels may call on it.
- A field captured by the body has its device copy in the GPU memory table;
  `gpuFieldView(lo, T, p)` is a field of the layout `lo` with element type
  `T` over device memory `p` from `gpuMalloc`, without a table entry.
- `x{i}` of a field view is the site of lane `i`, lane `i mod V` of outer
  site `i div V`, with every backend, as `{}` of a `Field`: for code that
  works lane by lane, such as the RNG fills, where each lane has its own
  generator (see [Views](#views)).
- Outside kernels and `threads:` blocks, `x.norm2` and `redot(x, y)` of a
  field view or subset return the sum over the sites and the ranks
  ([Reductions](#reductions)).

With the CPU backend and SIMD sites such a kernel gives the bits of the
same code in a `threads:` block, apart from sums (their order differs) and
functions whose SIMD form treats the lanes together (`expAH` scales by the
largest norm of the lanes). Lane by lane (`-d:gpuSimd=false`) fast math may
contract the products of the scalar code otherwise than those of the SIMD
code: results agree to rounding.

Rules that the CPU backend does not check:

- On a device `f[e]` is a view of the field: `let m = f[e]` refers to the
  field, where the CPU copies. Copy with `var m {.noInit.}: evalType(f[e])`
  and `m := f[e]` when the site changes before `m` is used. `adj` is a view
  everywhere: `r := r.adj` reads what it overwrites, as in `threads:` code.
- `gpuThreadNum`, `gpuNumThreads` and the iterators exist only in kernels
  and in the procs that a device kernel copies; elsewhere a device build
  stops in the C compile (`qexTid` undeclared).
- Loops over fields and loops over `gpuRange(m)` give a thread different
  shares; statements on the same data in one kernel use one kind.
- The launch copies `a[i]` of a loop `for e in a[i]` in the body (Nim passes
  it to the iterator by address, and the captures of a SYCL, CUDA or HIP
  kernel are constant); a template that loops over a field argument binds
  it to a `let` first.
- A kernel over a subset launches with the sites of the subset, for
  example `onGpu(lo.nEven): x.even := 0`; with `onGpu(lo)` half the threads
  wait.
- In a generic proc Nim looks up the `items` of `for e in f` where the proc
  is instantiated: generic code of a library writes `items(f)` (see
  [Kernels in generic procs](#kernels-in-generic-procs)).

## Views

A kernel picks a field with a run time index only through a view of fields
of one allocation. The view computes the pointer of field `q` from the one
pointer the kernel captures. A captured array of views indexed at run time
(`array[12, GpuField]`, `array[4, GpuHalo]`) is slow on devices: SYCL kept
such arrays in private memory (8.7 to 27 KB in the HYP kernels on PVC), and
OpenMP offload reads them at every access ([Speed on
devices](#speed-on-devices)).

### Fields of one allocation

```nim
type GpuFields*[V: static int, T] = object
  f*: GpuField[V,T]  # field 0
  st*: int           # outer sites from one field to the next
template `[]`*(x: GpuFields; q: int): GpuField  # field q, st*q outer sites after field 0
```

Four directions of links, `[4][n]`, are a `GpuFields` with `st =
lo.nSitesOuter`; the box fields below have `st` = the outer sites of the
box. From [`tests/base/tongpu.nim`](../tests/base/tongpu.nim):

```nim
let p = gpuMalloc(3*bytes)       # three fields of lo, one after the other
let x = GpuFields[lo.V, gpuType(ST)](f: gpuFieldView(lo, ST, p), st: no)
onGpu(lo):
  for e in s:
    s[e] := x[0][e] * x[1][e].adj * x[2][e] + x[1][e]
```

The accessors of views compute their pointers from integers. An accessor
template with `addr` makes Nim copy the operands that come before it in a
call (it treats the address as a possible write and keeps the order of
evaluation): whole SIMD sites, 2304 B per operand with `V = 16`, 3 to 4% of
the HYP smear on the CPU.

A whole site that precedes an adjoint of the same allocation in a product,
`x[0][e] * x[1][e].adj`, is copied once by Nim's C generator, as in host
code on the fields of one seq (QEX's `adj` takes an address); `a.adj * b`
or a product first avoids it.

### Read views

```nim
type GpuRead*[X] = object
  x*: X
template rd*(v: untyped): untyped = GpuRead[typeof(v)](x: v)
```

`rd(x)` of a `GpuField`, `GpuFields`, `GpuHalos` or `GpuHaloView` reads
the same sites; `rd(x)[q]` is the read view of field or direction `q`.
Lane by lane a site read through it is assigned whole to a `noInit` value
before it is used, so a device loads the site in one batch, as the array
kernels did with their `mload`; with SIMD sites it is the site in place.
Kernels write through the view itself:

```nim
let y = rd(x)
onGpu(lo):
  for e in r:
    r[e] := y[0][e] * y[1][e].adj * y[2][e] + y[1][e]
```

On PVC, in the sustained state, the HYP force with SYCL took 0.92 / 0.93
of the time of its array kernels with read views and 0.99 / 1.01 without
them, at 24^4 / 32^4. With OpenMP offload it took 1.01 / 1.01 and
1.05 / 1.05. With the CPU backend lane by lane at 16^4 (Xeon E5-2687W v2,
8 threads, 16 lanes) the gauge force took 50 ms with read views and 79 ms
without them, the HYP smear 232 and 330 ms. With SIMD sites the times are
the same. Lane by lane the fused multiply adds of the loaded values can
differ in the last bits: |dF|^2 of the gauge force was 2.4e-25, against
|F|^2 of order 1e6.

The gauge action, the gauge force and the staple sums of HYP read their
operands through read views. The link update reads through the views
themselves, and that form took the time of its array kernel on PVC.

### One lane

`x{i}` of a `GpuField` is lane `i` of the field: `x[SiteV[1](i)]`, and
with the CPU backend on a layout of one lane, where that index is the
whole SIMD site, lane 0 of the site. With SIMD sites on the CPU it
is lane `i mod V` of the vector of outer site `i div V`, and a store to it
loads the whole vector, replaces the lane and stores the vector. A kernel
that writes lanes gives all lanes of an outer site to one host thread: two
threads that store different lanes of one vector at the same time can lose
one of the stores.
The fill kernel of [`rng/rngGpu`](../src/rng/rngGpu.nim):

```nim
const L = when backendIsGpu: 1 else: V   # lanes of one index
onGpu(m):                                 # m = lanes of g.lo div L
  for o in gpuRange(m):
    for c in 0..<L:
      let i = o*L + c
      var a = rngLoad(s, V, i, R)
      for j in 0..<k: fn(y{i + j*l}, a)   # QEX's site fill: randTah3, gaussian, u1
      rngStore(s, V, i, a)
```

`randomTAH`, `gaussian` and `u1` of an RngGpu fill a field view with these
site fills, at each lane from its generator: the numbers that the host
fills of an RNGFieldV give. A view of several fields of the layout in one
allocation (`linkField` of a GpuGauge) gets them in turn at each lane, as
the host fills of a gauge field draw them.

### Links of a GpuGauge

[`gauge/gaugeGpu`](../src/gauge/gaugeGpu.nim) keeps the links and momenta
of all directions as one device array each, `[4][n div V][18][V]`.
`g.linkField(d)` is that array as one `ColorMatrix` field view of `4 n`
sites with no even sites (`d.ne = 0`), for code on every link alike;
`V` must be `VLEN`:

```nim
proc expUpdate*[V: static int](g: var GpuGauge[V]; p: ptr UncheckedArray[float]; t: float) =
  let u = g.linkField(g.u)
  let q = g.linkField(p)
  onGpu(4*g.n, 16):
    for e in items(u):
      u[e] := expAH(t*q[e]) * u[e]
  g.fresh = false
```

Without a GpuGauge a view of the same layout is built by hand:

```nim
var pv = gpuFieldView(lo, DColorMatrixV, p)
pv.d.n = 4*pv.d.n
pv.d.ne = 0
```

## Neighbors

A kernel reads neighbors on a box: the sites a rank computes on, with
their neighbors within one step in every direction, corners included. A
GpuGauge has a box, the halo of its links on it, and the loops of its
kernels; HypGpu computes on the same box.

### Example: neighbors and a reduction

A program that computes the sum over all sites and directions of
Re tr U_mu(x) U_mu(x+mu), and the largest sum over mu at one site, over all
ranks:

```nim
import qex, gauge, physics/qcdTypes
import gauge/gaugeGpu    # exports backend/accel, comms/halogpu, backend/cgfield

proc pairs[V: static int](g: var GpuGauge[V]): array[2, float] =
  g.update                       # the halo of the box holds g.u
  let b = g.box
  let h = rd(g.halos)            # read views of the 4 directions with their halos
  siteRed(h.x.f, e, [roSum, roMax]):   # the local sites of direction 0
    var t = trace(h[0][e] * h[0][b.nbrFwd(0, e)]).re
    for mu in 1..3:
      t += trace(h[mu][e] * h[mu][b.nbrFwd(mu, e)]).re
    [simdSum(t), simdMax(t)]

qexInit()
let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout
var g = lo.newGauge
var rng = lo.newRNGField(RngMilc6, 987654321)
g.random rng
threads: g.projectSU
var gg = newGpuGauge(lo)
gg.upload(gg.u, g)
echo pairs(gg)
gg.free
qexFinalize()
```

- `g.update` exchanges the halo of the box when the links changed
  ([An exchanged field](#an-exchanged-field-the-links-of-a-gpugauge)).
- `g.box` is the box, bound to a variable that the kernel captures
  ([The box](#the-box)); `b.nbrFwd(mu, e)` is the box site x+mu.
- `rd(g.halos)` reads the links of the four directions with their halos
  at any box site ([Read views](#read-views)).
- `siteRed` launches one kernel over the sites of a field view, here the
  local sites of direction 0 of the links, and reduces the values its body
  gives over the sites and the ranks ([Reductions](#reductions)). The local
  sites of a field of `lo` are box sites `0..<n` in both forms of the box,
  so a loop over a field view of `lo` gives box sites.
- With SIMD sites `t` holds the values of the `V` lanes of the site, and
  `simdSum` and `simdMax` reduce them; on lanes they return the number.

gaugeGpu's `actionA` is the same kernel with `plaqTr` of
[`gauge/plaquette`](../src/gauge/plaquette.nim), whose text also serves
threads code on QEX's Halo:

```nim
template plaqTr*(h, b, e, mu, nu: untyped): untyped =
  ## tr U_mu(x) U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+ at site e
  dot(h[nu][e] * h[mu][b.nbrFwd(nu, e)], h[mu][e] * h[nu][b.nbrFwd(mu, e)])
```

### The box

The box is plain data that kernels capture,
[`GpuBox`](../src/comms/halogpu.nim):

```nim
type GpuBox*[L: static int] = object
  nd*, n*, nb*: int   # directions; local sites 0..<n; box sites 0..<nb
  t*: ptr UncheckedArray[int32]    # [2 nd][nb]: x+mu at t[mu*nb + e], x-mu at t[(nd+mu)*nb + e]; -1 outside the box
  ord*: ptr UncheckedArray[int32]  # the box sites that kernels compute on, in kernel order
  nc*: int                         # entries of ord
  own*: ptr UncheckedArray[int8]   # L = V: the site holds a site of this rank
  cpy*: ptr UncheckedArray[int32]  # L = V: [ncpy][3] (halo site, source, xor of the lanes)
  mix*: ptr UncheckedArray[int32]  # L = V: [nmix][2] (box lane, lane that computes its site)
  ncpy*, nmix*: int
proc nbrFwd*[L: static int](b: GpuBox[L]; mu: int; e: SiteV[L]): SiteV[L]   # x+mu
proc nbrBck*[L: static int](b: GpuBox[L]; mu: int; e: SiteV[L]): SiteV[L]   # x-mu
template valid*(e: SiteV): bool                                          # inside the box
template owns*[L: static int](b: GpuBox[L]; e: SiteV[L]): bool          # holds a site of this rank
```

x+mu-nu is `b.nbrBck(nu, b.nbrFwd(mu, e))`. The box comes in the two forms
of `L`; a module builds the form of `siteLanes(V)`, and both compile in
every CPU build, so a test can run both.

**Lanes** (`GpuBox[1]`, `laneBox(lo)`): the local lanes `0..<n`, then each
site of another rank within reach, once, at `n + p` for its position `p`
in the receive buffer of a `GpuHaloEx` with blocks. A step that stays on
this rank ends on a local lane, so one rank has no halo. Each message
starts a block of `V` positions; positions between the messages are padding
lanes whose neighbors are all invalid and whose halo values are zero.
`ord` holds sub-groups of 16 lanes (`16*ord[k] ..< 16*ord[k] + 16`): the
local ones first, by tiles of 4 outer sites in each direction but the last,
which a tile holds whole; then those of the halo. In this order kernels
read the links at the neighbors of a site again while they are in the L2
cache.

**SIMD sites** (`GpuBox[V]`, `siteBox(hl)`, CPU backend with `V > 1`):
QEX's extended outer lattice of a HaloLayout of width 1 both ways, local
sites first. Its halo sites are of two kinds:

- computing halo sites lie outside the local range only in directions split
  across ranks. They hold lanes of other ranks, and lanes of this rank where
  a split direction is vectorized;
- copies lie outside in a direction that is not split: each holds the
  lattice sites of one box site with its lanes permuted by an xor.

`ord` holds the local sites, then the computing halo sites. With two
vectorized split directions (4 ranks on a 2x2 grid) a site of another rank
lies in two computing halo sites; one computes it.

```nim
proc laneBox*[V: static int](lo: Layout[V]): tuple[b: GpuBox[1]; gm: GatherMap; rev: seq[SendList]]
proc siteBox*[V: static int](hl: HaloLayout[Layout[V]]): tuple[b: GpuBox[V]; hm: HaloMap[Layout[V]]; rev: seq[SendList]]
```

`laneBox` gives the gather map of the exchanges of the box, and `siteBox`
the HaloMap for `Halo.update`; both give the reverse sends `rev` below.
Both are collective. Both raise ValueError for a local extent 1 in a
direction split over 2 ranks, where x-1 and x+1 would be one site of the
other rank. `siteBox` also raises it for a HaloLayout of another width, and
takes `V > 1`. `b.free` frees a box a module built. newGpuGauge builds its
box and the exchanges of its links:

```nim
when siteLanes(V) == 1:
  let (b, gm, rev) = laneBox(lo)
  for mu in 0..<nd: result.hx[mu] = newGpuHaloEx[float](gm, 18, n, V, getDefaultComm(), blocks = true)
else:
  let hl = lo.makeHaloLayout(w, w)  # w: width 1 in every direction
  let (b, bm, rev) = siteBox(hl)
  result.hm = bm
  for mu in 0..<nd:
    let f = RawField[V,DColorMatrixV](p: cast[ptr UncheckedArray[DColorMatrixV]](addr result.u[18*mu*n]))
    result.hq[mu] = makeHalo(hl, f, DColorMatrixV)
```

`RawField` of [`comms/halo`](../src/comms/halo.nim) is a field at a
device pointer (host memory with the CPU backend), so that QEX's Halo
updates the halo of a field in device memory.

### An exchanged field: the links of a GpuGauge

A GpuGauge has a box of reach 1 and the exchanges of its links:

| Member | What |
|---|---|
| `box: GpuBox[siteLanes(V)]` | the sites of the field kernels and their neighbors |
| `rev: seq[SendList]` | the box lanes that compute sites of other ranks, to their owners |
| `hx: array[4, GpuHaloEx[float]]` | lanes: the halo of each direction, with blocks |
| `hq: array[4, Halo[...]]`, `hm: HaloMap` | SIMD sites: QEX's halo of each direction and its map |
| `fresh: bool` | the halo of the box holds the current links |

```nim
type GpuHalos*[V: static int; T] = object   # the 4 link fields of one allocation with their halos
  f*: GpuField[V,T]                         # direction 0; direction mu lies mu*f.n outer sites further
  h*: array[4, ptr UncheckedArray[T]]       # the halo of each direction
  nh*: int
type GpuHaloView*[V: static int; T] = object  # one direction: outer site i < n at f[i], else h[i-n]
  f*, h*: ptr UncheckedArray[T]
  n*: int
proc halos*[V: static int](g: GpuGauge[V]): GpuHalos[V, gpuType(DColorMatrixV)]
```

`g.halos` is `g.u` with the halo of the box. `h[mu]` of a GpuHalos is the
GpuHaloView of direction `mu`, built from three selects, so a kernel
indexes no array at run time; `h[mu][e]` reads direction `mu` at any box
site `e`. `g.update` exchanges the halo of the box when `fresh`
is false and sets it:

- lanes: the four GpuHaloEx with blocks: their receive buffers are the halo
  in the layout of a link field;
- SIMD sites: `Halo.update` of the four directions with the map of
  `siteBox`, which fills the computing halo sites, then `fill(b, h)`, which
  gives each copy the permuted lanes of its source box site. Code that
  builds its own box with `siteBox` and exchanges a field with its map
  calls `fill` after `Halo.update` the same way.

`upload` to `g.u`, `expUpdate` and `reunit` clear `fresh`; code that writes
`g.u` itself sets `g.fresh = false`. The barrier in `update` keeps a peer
from rewriting a halo while a kernel of this rank still reads the
previous one: exchanges of one GpuHaloEx follow each other only after a
barrier or a global sum.

A kernel body names the box and the views as variables bound before the
launch (`let b = g.box`, `let h = g.halos`). `g.box` inside the body
captures `g`, which holds seqs and refs and has no `toGpu`: the compile
stops.

### A field computed on the box: fill

A kernel that computes a field on the box runs on `ord` with
`forBox` ([Loops on the box](#loops-on-the-box)), and a box field has room
for the box sites: `nf` fields of `nbo` outer sites in one allocation,

```nim
let nbo = when siteLanes(V) == 1: b.nb div V else: b.nb   # outer sites of a box field
let p = gpuMalloc(nf*nbo*sizeof(ST))
let w = GpuFields[V, gpuType(ST)](f: gpuFieldView(lo, ST, p), st: nbo)
```

The first `n` sites of each box field are a field of `lo`: `for e in w[q]`
visits the local sites. Kernels on `ord` leave two kinds of SIMD sites
wrong:

- lanes of this rank in computing halo sites, and with two vectorized split
  directions the second of the two sites that hold a site of another rank
  (`mix`): computed in place they miss neighbors beyond the edge of the
  extended lattice (1.7e-3 error in the HYP force at 2 ranks without this,
  3e-30 with it);
- copies, which no kernel computes.

```nim
proc fill*[L, V: static int; T](b: GpuBox[L]; x: GpuFields[V,T]; nf: int)  # after a kernel on the box
proc fill*[L, V: static int; T](b: GpuBox[L]; h: GpuHalos[V,T])           # the copies, after Halo.update
```

`b.fill(w, nf)` gives the lanes of `mix` the values of the lanes that
compute their sites, then the copies the lanes of their sources, for the
`nf` fields of `w`, in a `threads:` block of its own. With lanes it returns
at once. Call it before a kernel reads the field at neighbors. A field
computed only on local sites (forLocal) and read at neighbors needs `fill`
as well: it gives the halo lanes of this rank their values. The lanes of
other ranks keep what the allocation holds; hypGpu zeroes its box fields
once. A second proc for the program of the example above computes
W_mu(x) = U_mu(x) U_mu(x+mu) on the box, then
sum_x sum_mu Re tr W_mu(x-mu) U_mu(x+mu):

```nim
proc lines[V: static int](g: var GpuGauge[V]): float =
  type T = gpuType(DColorMatrixV)
  g.update
  let b = g.box
  let h = rd(g.halos)
  let nbo = when siteLanes(V) == 1: b.nb div V else: b.nb
  let p = gpuMalloc(4*nbo*sizeof(DColorMatrixV))
  let w = GpuFields[V,T](f: gpuFieldView(g.lo, DColorMatrixV, p), st: nbo)
  forBox(b, 4, mu, e):           # field mu at each box site e of ord
    let f = b.nbrFwd(mu, e)
    if f.valid: w[mu][e] := h[mu][e] * h[mu][f]
    else: w[mu][e] := 0
  b.fill(w, 4)                   # SIMD sites: lanes of mix, then the copies
  let wr = rd(w)
  let r = siteRed(h.x.f, e, [roSum]):
    var t = trace(wr[0][b.nbrBck(0, e)] * h[0][b.nbrFwd(0, e)]).re
    for mu in 1..3:
      t += trace(wr[mu][b.nbrBck(mu, e)] * h[mu][b.nbrFwd(mu, e)]).re
    [simdSum(t)]
  gpuFree(p)
  r[0]
```

Without `b.fill(w, 4)` the program gives 8.26 in place of -1.19 at 1 rank
with SIMD sites: the copies hold what the allocation held. Every box site
of `ord` gets a value, also where its neighbor leaves the box (`valid` is
false there) and at the padding lanes of the box of lanes.

### Sites of other ranks: rev

A kernel on the box computes values at sites of other ranks, as the HYP
force does for the links of the halo. `rev` sends them to their owners:
with lanes every halo lane, with SIMD sites the lanes of computing halo
sites that compute sites of other ranks, each site once. One `GpuHaloEx`
built from `rev` serves both forms; from the box test of
[`tests/base/taccel.nim`](../tests/base/taccel.nim):

```nim
var sl = rev                      # makeGatherMap sorts its argument
let gr = c.makeGatherMap(sl)      # collective
let rx = newGpuHaloEx[float](gr, 18, nbl, V, c, blocks = true)  # nbl = V*nbo, the box lanes
rx.pack(cf)                       # cf: one box field, 18*nbl reals
rx.start
rx.wait
let rp = recvPos(gr, V)
# received element k: position rp[k] of rx.rbuf, component r at
# (p div V)*18*V + r*V + p mod V, for local lane gr.rdest[k]
```

A local lane can receive from several ranks (a corner site of a 2x2 rank
grid from three): the kernel that adds them reads, per local lane, a table
of its positions built on the host from `gr.rdest` and `recvPos`.

## Loops on the box

```nim
template forBox*[L: static int](b: GpuBox[L]; np: int; q, e, body: untyped)
template forLocal*[L: static int](b: GpuBox[L]; np: int; q, e, body: untyped)
template forLinks*[V: static int](g: var GpuGauge[V]; mu, e: untyped; body: untyped)
```

- `forBox(b, np, q, e): body` runs body for the `np` fields `q` at each box
  site `e` of `ord`, in one kernel; `forLocal` at each local site. Loops
  over the sites of a field view, `for e in f`, are those of [Field
  code](#field-code).
- Lanes: one `(q, lane)` per device thread in sub-groups of 16, the `np`
  fields of 16 lanes in consecutive sub-groups in the order of `ord`, which
  then run close in time and share the loads of their neighbors in the
  caches. On the CPU backend a host thread takes whole groups of 16 indices
  (16 lanes of one field): a lane store reads and rewrites its whole SIMD
  vector, and two threads would otherwise share one.
- SIMD sites: each site of `ord` (or each local site), then its `np`
  fields.
- `forLinks(g, mu, e): body` of gaugeGpu runs body for the link of each
  direction `mu` and local box site `e`:

  ```nim
  g.update
  forLocal(g.box, 4, mu, e): body
  ```

  The exchange of the halo comes first, then one kernel over the local
  sites in the order of forLocal, the order of the HYP kernels. body may
  read `g.u` at e, x+-nu and x+mu-nu.

The gauge force of gaugeGpu multiplies by U_mu(x) once per link: over the
staples S of the plaquettes P = U_mu(x) S,

    F_mu(x) = TAH U_mu(x) sum_S conj(c_p/3 + 2 c_a/9 tr U_mu(x) S) S,   tr U_mu(x) S = dot(U_mu(x)^+, S)

13 matrix products per link against 18 for the plaquettes one by one.

```nim
let b = g.box
let h = rd(g.halos)
let pv = GpuFields[V, gpuType(DColorMatrixV)](f: gpuFieldView(g.lo, DColorMatrixV, p), st: g.lo.nSitesOuter)
let cp = c.plaq/3.0
let ca = 2.0*c.adjplaq/9.0
forLinks(g, mu, e):
  var f {.noInit.}, s {.noInit.}: evalType(pv[0][e])
  f := 0
  let em = b.nbrFwd(mu, e)
  for k in 0..2:
    let nu = k + ord(k >= mu)  # nu != mu without a branch: the device threads of a warp differ in mu
    let en = b.nbrFwd(nu, e)
    let eb = b.nbrBck(nu, e)
    let ec = b.nbrBck(nu, em)
    s := h[nu][em] * h[mu][en].adj * h[nu][e].adj  # S = U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+
    f += (cp + ca*dot(h[mu][e].adj, s).adj) * s  # tr U_mu(x) S = dot(U_mu(x)^+, S)
    s := h[nu][ec].adj * h[mu][eb].adj * h[nu][eb]  # S = U_nu(x+mu-nu)^+ U_mu(x-nu)^+ U_nu(x-nu)
    f += (cp + ca*dot(h[mu][e].adj, s).adj) * s
  s := h[mu][e] * f
  f.projectTAH s
  pv[mu][e] -= t*f
```

A body that works on the lanes of a site as arrays loops over them.
setLinks of StagGpu reads the local links from the array of the gauge
field, `let u = g.u` before the launch, and the halo lanes from `h` of the
box view `h[mu]`:

```nim
const L = siteLanes(V)
forLinks(g, mu, si):
  let sj = b.nbrBck(mu, si)  # x-mu
  let hh = cast[ptr UncheckedArray[float]](h[mu].h)  # lane k >= n of the box at lo18(V, k-n)
  for l in 0..<L:  # the lanes of si and of sj
    let k = L*si[] + l
    let kb = L*sj[] + l
    let ol = nl*mu*n + uo(V, k, nl)
    var x {.noInit.}: array[18, float]
    mload(x, u, 18*mu*n + lo18(V, k), V)
    let sf = sg[mu*n + k]
    put(lf, ol, V, x, sf, nl)
    if kb < n: mload(x, u, 18*mu*n + lo18(V, kb), V)
    else: mload(x, hh, lo18(V, kb - n), V)
```

The halo storage of both forms is in the layout of a link field (lanes:
receive position p of the blocks; SIMD sites: halo site p div V, lane
p mod V).

**Copies from the array of the field.** The views of the box form their
addresses through integer casts: with `addr` Nim copied whole sites. nvcc
and clang emit generic loads (LD in place of LDG) for such an address.
setLinks, which only moves links, shows it most. On H100 with nvcc its
SASS through the views held 23 LDG and 36 LD,
before this work 177 to 194 LDG, and it moved data at 63 to 65% of the DRAM
peak against 84%. setLinks per launch at 24^4 (`staghmcgpu` on H100 and
MI300X, `staghmcgpu_sh` in double precision on GB300 and GH200):

| Device, backend | before this work [us] | through the views of the box [us] | from the array of the field [us] |
|---|---|---|---|
| H100, nvcc | 281.6 | 397.5 | 277.8 |
| H100, clang CUDA | 283.2 | 392.0 | 290.5 |
| GB300, nvcc | 144.8 | 174.5 | 145.5 |
| GH200, nvcc | 219.5 | 317.8 | 201.8 |
| MI300X, HIP | 222.2 | 221.9 | 222.9 |

A kernel that only copies local data therefore reads them from the array
of the field. On PVC setLinks took 0.85 to 0.88 of its time before this
work with the loads from the array, and was faster than before with the
views too. Views that form their addresses by pointer arithmetic were
measured as well: on H100 setLinks took its time before this work, the
gauge force 0.92 to 0.94 of its time with clang and 0.99 with nvcc (0.93 on
MI300X), and the plaquette and action kernels 1.06 to 1.12 of theirs. The
views keep the casts.

**The order of the sites.** An earlier forLinks ran direction major: one
direction of the links of all sites, then the next. In forLocal's order the
four directions of a sub-group of 16 lanes run in consecutive sub-groups,
and the links that one direction reads at the neighbors are still in the L2
cache when the next direction reads them. On H100 the gauge force at 32^4
read 9.8 GB per call from memory direction major and 2.5 GB in forLocal's
order, with L2 hits of 28 to 31% against 65 to 69%. The kernel text timed
in both orders had a branch on `nu != mu` and 18 matrix products per link;
at 32^4 on one device:

| Device, backend | direction major [ms per call] | forLocal's order [ms per call] | array kernel [ms per call] |
|---|---|---|---|
| PVC (one tile at 215 W), SYCL | 8.45 | 5.85 | 8.28 |
| PVC (one tile at 215 W), OpenMP offload | 8.23 | 5.81 | 8.14 |
| MI300A, HIP | 3.90 | 2.78 | 5.88 |
| MI300X, HIP | 2.97 | 2.21 | 4.69 |
| H100, nvcc | 3.17 | 1.97 | 3.90 |
| H100, clang CUDA | 3.40 | 1.73 | 2.99 |
| GB300, nvcc | 16.71 | 22.11 | 15.35 |
| GH200, nvcc | 2.769 | 1.946 | 3.543 |

In forLocal's order a trajectory of `staghmcgpu_sh` takes 0.982 to 0.991
of its time in the direction major order on PVC with both backends on 1
and 2 tiles, 0.988 (nvcc) and 0.976 (clang) on one H100, and the same time
within 1% on 2 H100 and on MI300X; on GB300, with the branch, 1.015 (24^4,
double precision). With SIMD sites on the CPU backend (EPYC 7742) the
gauge force took 2.96 ms in forLocal's order against 3.01 ms direction
major at 24^4 on 32 ranks of 4 threads, 13.0 against 13.5 ms at 32^4, and
6.76 against 9.91 ms at 16^4 on one rank of 16 threads.

**No branch on the field index.** In a body of forBox or forLocal, and so
of forLinks, control flow depends on the site alone: no branch on `q`,
`mu` or `nu`, and no loop count that depends on them. The device threads
of one field are a group of 16 lanes, so an NVIDIA warp of 32 threads holds
2 fields and an AMD wavefront of 64 holds 4. A warp runs every pass that
any of its threads needs: with `if nu != mu` inside `for nu in 0..3` each
warp ran four passes where a thread needs three. Arithmetic selection costs
nothing:

```nim
for k in 0..2:
  let nu = k + ord(k >= mu)  # the three directions other than mu
for j in 0..1:
  let a = other(mu, nu, j)   # the two other than mu and nu (hypGpu)
```

Conditions on the site (`valid`, `b.owns`) diverge only at the edge of the
box. On PVC a sub-group of 16 lanes runs one field, and the CPU backend
runs the 16 lanes of a field in one host thread: there the branch does not
diverge. On PVC the gauge force without it still took 5.454 against 5.818
ms with SYCL at 32^4.

On GB300 the kernels are bound by the FP64 instructions they issue. Field
over array of the gauge force at 24^4 / 32^4 with nvcc: direction major
1.089 / 1.087, forLocal's order with the branch 1.441 / 1.440, without the
branch 1.090 / 1.088, and with the product by U_mu(x) once per link
0.981 / 0.979. FP64 instructions per link, Nsight Compute at 16^4:

| Kernel | thread instructions per link | warp instructions x 32 per link |
|---|---|---|
| array kernel | 2201 | 2201 |
| forLocal's order, with the branch | 2372 | 3144 |
| without the branch | 2372 | 2372 |
| without the branch, 13 products | 2108 | 2108 |

A warp instruction of the kernel with the branch had 24.2 active threads
on average, those of the others 32.0. Four HYP kernels took their
directions with branches. Without them on GB300 the HYP smear takes 0.841
of the time of the array kernels in place of 1.001 and the force 0.807 in
place of 0.956, at 24^4 and 32^4, with 31.4 to 32.0 active threads per warp
instruction in the four kernels in place of 24.1 to 25.6. On H100 the four
kernels take 0.82 to 0.93 of their time with the branches. On MI300A the
smear takes 0.91 to 0.93 and the force 0.93 to 0.99 of their time with
them; on MI300X, where the HYP kernels are bound by memory bandwidth, level
3 of the smear takes 0.93 to 0.95, and the other three kernels move by -6
to +8%. On
PVC the four kernels move by -2.8 to +3.4%, and one of them, the thin links
of the force, now spills 1280 B per hardware thread with SYCL and 896 B
with OpenMP offload. The array kernels from before this work hold the same
branches (1.25 to 1.50 warp instructions per thread instruction in four of
them on GH200), and the field kernels now run ahead of them on the NVIDIA
devices.

The gauge force at 32^4 on one device, in forLocal's order:

| Device, backend | with the branch, 18 products [ms per call] | without the branch, 18 products [ms per call] | without the branch, 13 products [ms per call] | array kernel [ms per call] |
|---|---|---|---|---|
| PVC (one tile), SYCL | 5.818 | 5.454 | 5.234 | 8.18 |
| PVC (one tile), OpenMP offload | 5.865 | 5.743 | 5.505 | 8.22 |
| MI300X, HIP | 2.363 | 2.056 | 2.047 | 4.758 |
| MI300A, HIP | 2.814 | 2.366 | 2.362 | 5.735 |
| H100, nvcc | 1.967 | 1.353 | 1.333 | 3.904 |
| H100, clang CUDA | 1.727 | 1.532 | 1.459 | 2.990 |
| GB300, nvcc | 22.11 | 16.71 | 15.03 | 15.35 |
| GH200, nvcc | 1.948 | 1.276 | 1.269 | 3.548 |

**Sub-groups of 16.** Kernels that hold more than two matrices at a time
launch with `onGpu(n, 16)`; forBox, forLocal and forLinks do. A sub-group
runs in one hardware thread of an Intel GPU, whose registers its lanes
share: with 16 lanes each lane has twice the registers it has with 32, and
the matrices of such a kernel stay in registers. On PVC the gauge force as
field code took 1.5 to 2.1 times its array kernel without them. The link
update with `expAH` took 2.05 ms in place of 1.77 ms at 32^4 with SYCL and
`IGC_DisableRecompilation=1`, and 25.4 ms without the variable, where IGC
compiled the kernel a second time: a kernel that does not spill has one
compile attempt ([GPU backends](gpu_backends.md#sycl-intel-pvc)).

## HYP smearing on the box

[`gauge/hypGpu`](../src/gauge/hypGpu.nim) is field code on the box of the
GpuGauge and computes what `hypsmear2` computes:

    V1_mu,nu = P[(1-alpha1) U_mu + a_1 S_nu(U_nu, U_mu)]
    V2_mu,nu = P[(1-alpha2) U_mu + a_2 sum_{a != mu,nu} S_a(V1_a,b, V1_mu,b)],  b != mu,nu,a
    V3_mu    = P[(1-alpha3) U_mu + a_3 sum_{nu != mu} S_nu(V2_nu,mu, V2_mu,nu)]
    S_nu(X, Y)(x) = X(x) Y(x+nu) X(x+mu)^+ + X(x-nu)^+ Y(x-nu) X(x-nu+mu)

with a_1 = alpha1/2, a_2 = alpha2/4, a_3 = alpha3/6 and P the projection
of `projectU`. A box site computes level 1 only where all its staples lie
in the box. It computes level 2 where x+mu lies in the box, from the
staples that lie in it: at the edge of the box level 2 holds partial sums,
which the local level 3 never reads and the force gives zero chains.
Levels and chains are box fields of one allocation each, the pairs
mu != nu at field `3 mu + nu - [nu > mu]`:

| Kernel | Loop | What |
|---|---|---|
| smear, level 1 | forBox 12 | V1 where all staples lie in the box; then `fill` |
| smear, level 2 | forBox 12 | the staples of `rd(v1)` in the box; then `fill` |
| smear, level 3 | forLocal 4 | staples of `rd(v2)` |
| force, level 3 | forLocal 4 | `projectUderiv` of the chain; `fill` (zero on the lanes of other ranks) |
| force, level 2 | forBox 12 | staple derivatives, each term where its chain site holds a site of this rank (`b.owns`); `fill` |
| force, level 1 | forBox 12 | each term where its chain site lies in the box; `fill` |
| force, thin links | forBox 4 | the same; the force on every box site |
| force, reverse exchange | one GpuHaloEx from `rev` | the force on box lanes of other ranks, 4 directions in one exchange |
| force, TAH | forLocal 4 | adds the received values, then p += TAH(F U^+) |
| reunit | siteRed of linkField | `checkSU`, `projectSU`, `checkSU`: two sums, two maxima |

Level 1 of the smear:

```nim
forBox(b, 12, q, e):
  let mu = q div 3
  let nu = q - 3*mu + int(q - 3*mu >= mu)
  let fmu = b.nbrFwd(mu, e)
  let fnu = b.nbrFwd(nu, e)
  let bnu = b.nbrBck(nu, e)
  if fmu.valid and fnu.valid and bnu.valid:
    let fmubnu = b.nbrBck(nu, fmu)
    if fmubnu.valid:
      var s {.noInit.}, r {.noInit.}: evalType(fv[0][e])
      s := m1*hu[mu][e]
      staple(s, a1, hu[nu], hu[mu], e, fnu, fmu, bnu, fmubnu)
      v1x[q][e] := s
      r.projectU s
      v1[q][e] := r
b.fill(v1, 12)
```

`hu = rd(g.halos)` are the links with their halos, `fv` the smeared links,
`staple` the two terms of S_nu. The kernels of 12 fields take mu and nu
from the field index `q` as above; smear level 3 and the thin links of the
force sum over the three directions other than mu, smear level 2 and force
level 1 over the two other than mu and nu, both without a branch ([Loops on
the box](#loops-on-the-box)):

```nim
template other(mu, nu, j: untyped): untyped =
  ## direction j (0 or 1) of the two other than mu and nu, ascending
  (let otA = j + ord(j >= min(mu, nu)); otA + ord(otA >= max(mu, nu)))
for j in 0..2:
  let nu = j + ord(j >= mu)  # level 3, thin links
for j in 0..1:
  let a = other(mu, nu, j)  # level 2, force level 1
```

The kernels read the links and the staple operands (v1, v2 and the chains
c1, c2, c3) through read views, the inputs of `projectU` and
`projectUderiv` through the views themselves.

The first smear allocates the box fields for the box of its GpuGauge and
builds the reverse exchange (collective); later calls take a GpuGauge with
that box, and smear and force stop with qexError on another one. With SIMD
sites the box fields hold the whole extended outer lattice, copies
included: 2.44 times the sites of a field at 16^4 on one rank with 16
lanes, 1.6 times at 32^4. On devices the box holds the local lanes and the
received ones.

The force on the box lanes of other ranks travels in one GpuHaloEx for the
4 directions: box lane k of direction mu is lane `mu*V*nbo + k` of the box
field as one field and goes to link `mu*n + l` of its owner. A local link
can receive from several ranks, so the TAH kernel reads a table
`[nq][4 n]` of receive positions per local link:

```nim
var sl: seq[SendList]
for mu in 0..3:
  for s in g.rev:
    sl.add SendList(sidx: int32(mu*V*nbo) + s.sidx, drank: s.drank, didx: int32(mu*n) + s.didx)
let gr = lo.comm.makeGatherMap(sl)
h.rx = newGpuHaloEx[float](gr, 18, 4*V*nbo, V, lo.comm, blocks = true)
```

## Reductions

```nim
type GpuRedOp* = enum roSum, roMax
proc newGpuSum*[T](n: int; ops: openArray[GpuRedOp] = []): GpuSum[T]
  # for kernels of up to n threads; T float or array[m, float]; ops: the
  # operation of each component, sums past its end
gs.reduce(x, has = true)    # in a kernel, once in every thread
proc value*[T](x: GpuSum[T]): T             # after the kernel: this rank
proc missing*(x: GpuSum): bool              # devices: a thread handed a maximum no value
proc free*(x: GpuSum)
template siteRed*[N: static int](x: GpuField|GpuSubField; e: untyped;
                                ops: array[N, GpuRedOp]; body: untyped): array[N, float]
proc norm2*(x: GpuField|GpuSubField): float
proc redot*(x: GpuField|GpuSubField; y: GpuField2|GpuSubField2): float
```

`siteRed(x, e, ops): body` runs body at the sites of a field view or
subset in one kernel, one lane per device thread; call it outside kernels
and `threads:` blocks. The kernel is queued (`onGpuQueue`), and the read
of the sums waits for it, so body names views and plain data and no
`Field`. A synchronous launch followed by the read waits twice: on MI300X
that cost 5 to 11 us per call, and the momentum norm took 1.07 of the time
of its array kernel at 24^4 with it and 0.92 queued. Body gives the values
of site `e` as an `array[N, float]`: their sums or maxima over the lanes
of the site, with `simdSum` and `simdMax` (convert single precision with
`float(...)`). Body may also write site `e` of fields, as a kernel
statement does. The result combines the values over the sites and the
ranks, component `c` with `ops[c]`. The force stats of hmcActionGpu,
`f += ft` with the sums of |ft|^2 and |ft|^4 and the largest |ft|^2:

```nim
let f = h.gg.linkField(h.f)
let ft = h.gg.linkField(h.ft)
let fs = siteRed(f, e, [roSum, roSum, roMax]):
  f[e] += ft[e]
  let q = norm2(ft[e])
  [simdSum(q), simdSum(q*q), simdMax(q)]
```

`x.norm2` and `redot(x, y)` are siteRed of one sum. siteRed owns one
GpuSum per `N` and grows it to the largest launch.

A GpuSum of one's own:

```nim
var gs = newGpuSum[array[2, float]](n, [roSum, roMax])
onGpu(n):
  var r: array[2, float]
  var has = false
  for i in gpuRange(n):
    let v = -float(i + 1)
    r[0] += v
    if not has or v > r[1]: r[1] = v
    has = true
  gs.reduce(r, has)
let s = gs.value                  # this rank; the caller adds the ranks
gs.free
```

- Order: sums per thread from 0 in loop order, then the threads in an
  order fixed by the thread count (`sumFixed` on devices, the thread
  numbers on the CPU), then siteRed's `allReduce` (`allReduceMax` for
  maxima): a sum has the same bits for one build, thread count and rank
  count.
- A maximum starts from the first value of each group, never from a
  number that stands for none. `sumFixed(r, a, w, h, m, n, mx)` takes the
  operations as the bit mask `mx = redMask(ops)` (bit c: component c is a
  maximum).
- A device combines the value of every thread of the kernel. A kernel
  with a maximum launches as many threads as it has items, as siteRed
  does, so that each thread has a value. A device thread that says
  `has = false` to a maximum marks the GpuSum, and `value` stops the
  program with "GpuSum: a maximum of a kernel in which a device thread
  handed no value". `missing` tells it without stopping, for tests. For a
  sum the device adds what such a thread hands, the 0 it starts from.
- With the CPU backend `has = false` says that a host thread has no value
  (a thread without sites of a small field), and `value` combines the
  threads with a value in the order of their numbers.
- siteRed of a maximum needs sites of the view on every rank. A maximum
  of no values on a rank stops the program at once with "a maximum of no
  values (siteRed: no sites of the view on this rank)"; it calls qexFatal,
  since qexError would wait at a barrier that the other ranks never reach.
  Sums over a rank without sites give 0.
- `reduce` once in every thread of every kernel: a thread that skips it
  leaves the value of the previous kernel in the GpuSum.
- Declare a GpuSum and launch its kernels outside `threads:` blocks; the
  GpuSum is a ref with every backend, and copies share it.
- In a test of a reduction take values with a negative maximum, so that a 0
  standing for "no value" shows, and a subset smaller than the host
  threads.
- In code generic over `T`, `when T is array: ... elif cond:` makes `cond`
  a compile time condition: write a run time test as an `if` of its own.

`SumX` adds exactly through integer words, with equal bits at any rank
count; `gpuSum` adds the values of a kernel loop in the fixed order. The
[staggered section](gpu_backends.md#cg-modes-and-communication) describes
both.

On PVC one site per device thread is faster than the 16 sites per thread
of `gpuSum`: the plaquette at 16^4 / 24^4 / 32^4 took 0.24 / 0.66 /
2.19 ms against 0.77 / 1.37 / 2.73 ms (OpenMP offload).

## QEX maths in kernels

On devices a kernel copies the body of every unmarked proc that it calls
(`inlineProcs` of [`base/metaUtils`](../src/base/metaUtils.nim)); with the
CPU backend, also lane by lane, procs stay calls. QEX's products, sums,
adjoints, `trace`, `dot`, `redot`, `norm2`, `projectTAH`, `expAH`,
`projectU`, both forms of `projectUderiv`, `projectSU`, `checkSU` and the
RNG site fills work in kernels this way. `exp` exceeds the iteration limit
of the compiler's VM. With `STATIC_UNROLL=1` (HIP, clang CUDA) the copies
of large kernels exceed its default 10^7 iterations ("interpretation
requires too many iterations"), and the build raises the limit to 10^9
([GPU backends](gpu_backends.md#cuda-with-clang)).

What a copied proc may contain:

- Declarations whose type names a local, a parameter, a var parameter, a
  static or a generic parameter: `var c0, c1, c2: type(tr)`,
  `var u {.noInit.}: type(r)` of a var parameter `r` (the value type),
  `var a: array[k, float]` with `k: static int`. Each declaration of the
  copy takes the type the compiler gave it in the proc.
- `typeof` of a parameter in an expression: `typeof(x)(1)`,
  `default(type(x))`.
- Static parameters in both forms, `static[T]` and `static T`, with any
  constant argument.
- A local with pragmas, or a loop variable, that redeclares a parameter.
- min, max and abs of floats: system procs whose bodies call only magics
  and C functions are copied. Other procs of Nim's system module stay
  calls.

What fails, and how it shows:

- A proc that returns a `var`, or whose `emit` names a parameter or
  `result` in its C text: "... returns a var: inlineProcs cannot copy it;
  mark it gpuInline or gpuCall" and "... names a parameter in the text of
  an emit". Mark such procs.
- A type section in a copied proc: the copy drops it.
- A call of a host function inside a kernel, such as a system proc that
  calls other procs or returns a var (`a[^1]` of a var array; write
  `a[a.len-1]`): the Nim phase, SYCL and OpenMP offload compile it; the
  device compile of CUDA and HIP stops with "call to __host__ function from
  __device__ function".
- A field view as the var argument of a proc that declares a temporary of
  `type(r)` (the three argument `projectUderiv`, `projectSU`): the
  temporary is a view without storage on devices and lane by lane (the
  lane build ran without end). Pass a value:

  ```nim
  var r {.noInit.}: evalType(x[e])
  r.projectUderiv(x[e], c[e])
  d[e] := r
  ```

- `cast[type(x)](y)` in a copied proc names `x` again in the kernel: no
  symbol, a variable of the caller of that name (a wrong type without an
  error), or "Internal ERROR: replaceNonDeclSym: multiple x found". Cast
  to a named type.
- `m += 0.5` for a site value of a `Color` field is undefined in QEX, in
  threads code as well ("type mismatch"); write `m[] += 0.5`.

From [`tests/base/tongpu.nim`](../tests/base/tongpu.nim):

```nim
onGpu(lo):
  for s in x:
    var r {.noInit.}, q {.noInit.}: evalType(x[s])
    r.projectU x[s]
    u[s] := r
    q.projectUderiv(r, x[s], c[s])
    d[s] := q
    q.projectUderiv(x[s], c[s])
    e[s] := q
```

**Few live matrices.** A kernel whose temporaries do not fit in registers
spills, and on PVC IGC then compiles it a second time unless the build sets
`IGC_DisableRecompilation=1` ([GPU
backends](gpu_backends.md#sycl-intel-pvc)). Keep the number of matrix
temporaries that live at the same time small, through the algebra if
needed; the order of the statements does not do it. `sylsolve` of
[`maths/projUderiv`](../src/maths/projUderiv.nim), the Sylvester solve of
`projectUderiv`, uses for 3x3 matrices, with d = adj a, t = tr a,
s = tr d, r = det a and c2 = 1/(2 (s t - r)),

    A = a - t,  D = d - r/t
    x = c2 ((s - r/t) c + A c A + (t/r) D c D)

four products with at most five matrices live; the form before held six
products until its last statement. On PVC the HYP force kernels spilled 9
to 10 KB per hardware thread with the six products and 0 to 1.5 KB with
four. At 32^4 the kernel of `projectUderiv` alone took 1.42 (SYCL) and 1.15
(OpenMP offload) of the time of hypGpu's array kernel with six products,
0.83 and 0.88 with four. The six products added one after the other helped
SYCL only; the OpenMP offload compiler reordered them and spilled 9 KB as
before. `a` must be positive definite, as (x^+ x)^1/2 is at both callers,
and `x` and `c` distinct.

Declare the temporaries of a proc that kernels copy with
`evalType(x)` of a parameter and give each name its own pragma: in
`var a, b {.noInit.}: T` the pragma marks only `b`.

**Staple terms under conditions.** The terms of a sum of products that
share operands stand each under a condition of its own, a run time value,
as `symderiv` of hypGpu writes them:

```nim
template symderiv(hit, s, x, y, cx, cy, e, fnu, fmu, bnu, fmubnu, has: untyped) =
  if fnu.valid and fmu.valid and (has(e) or has(fnu) or has(fmu)):
    hit = true
    if has(e): s += cx[e] * y[fnu] * x[fmu].adj
    if has(fnu): s += x[e] * cy[fnu] * x[fmu].adj
    if has(fmu): s += x[e] * y[fnu] * cx[fmu].adj
  if bnu.valid and fmubnu.valid and (has(bnu) or has(fmubnu)):
    hit = true
    if has(bnu): s += (cx[bnu].adj * y[bnu] + x[bnu].adj * cy[bnu]) * x[fmubnu]
    if has(fmubnu): s += x[bnu].adj * y[bnu] * cx[fmubnu]
```

As straight code of five terms the device compiler keeps the shared
matrices in registers across the terms. On PVC at 32^4 the thin link
kernel took 1.58 (SYCL) and 1.36 (OpenMP offload) times its array kernel
as straight code, and 1.00 and 1.01 with a condition per term. Level 1 of
the HYP force went from 1.31 and 1.15 to 1.06 and 1.07. The faster kernels
load a shared matrix once per term: the thin links kernel loads 306
doubles per pass of its direction loop, 216 as straight code (SYCL). On
the CPU both forms take the same time.

## Kernels in generic procs

Nim resolves some names of a kernel in a generic proc only where the
outermost instance of the proc is made, the program, and the procs of
gaugeGpu, hypGpu and hmcActionGpu are generic in `V`. A name that the
program does not see stops the compile; under `when compiles` the call is
dropped and the program builds. The forms found:

| Form | Error |
|---|---|
| a kernel that captures a variable whose `toGpu` lies in another module: a GpuSum (every `siteRed`, `norm2`, `redot` of views), a Field or a seq of Fields | "kernel variable 'gpuS' of type GpuSum[...] has no toGpu and is not plain data" |
| a field expression in a kernel statement (`p := -p`, `x := a*y + z`, `adj`): the `[]` of GpuFieldExpr | "type mismatch: gpuX[gpuE] ... GpuFieldExpr[...]" at cgfield.nim |
| `[]` of GpuHalos, GpuHaloView and GpuRead, nbrFwd and nbrBck of GpuBox, through a template of another module (`plaqTr` of gauge/plaquette) | "type mismatch ... GpuHalos[16, ...]" |
| a proc that a generic proc calls before its declaration (`g.halos` in `update`) | "undeclared field: 'halos'" |

Statements without an expression (`p -= f`, `x := 0`, `x.odd := 0`) and
explicit site code (`for e in items(p): p[e] := -p[e]`) need no `[]` of
GpuFieldExpr. Procs that are not generic find every name in their module.
The body of a template
that such a kernel expands finds the procs and templates declared before
the template in its module and those the program sees: cgfield declares
the read views after the site accessors of GpuField for that reason.

A library module whose generic procs launch such kernels exports what they
need, with one comment line that says why, and declares a proc before its
first use:

| Module | Exports |
|---|---|
| backend/cgfield | backend/accel (norm2, redot, siteRed) |
| gauge/gaugeGpu | backend/accel, comms/halogpu, backend/cgfield except `n`, `p` |
| gauge/hypGpu | backend/accel, comms/halogpu |
| hmc/hmcActionGpu | backend/accel, backend/cgfield, comms/halogpu |

The exports reach programs that import the module. A program that imports
a module that imports gaugeGpu sees them only where that module exports
them too: a program that imports hmc/hmcActionGpu and not comms/halogpu
stopped at the `[]` of a read view of the box until hmcActionGpu exported
halogpu. Programs import the library modules and nothing else for this.

The silent form: `metropolis` calls `generateReverse` under `when
compiles`, and with `p := -p` in it and without cgfield in
eightFlavorSMGgpu the reverse trajectory was skipped; the program built,
and only the reversibility check of `tests/extra/teightFlavorSMG`
(dH0 = -73737) showed it. A change of a generic kernel needs a run of the
programs that instantiate it, beyond their build.

## What a body may name

The launch captures every outer variable that the body names:

| Variable | In the kernel |
|---|---|
| has `toGpu(x)` (numbers, `Field`, seq, `Halo`, `GpuSum`, your own types) | `getGpu(x, toGpu(x))`; the finalizer calls `fromGpu(x, g)` |
| other plain data (pointers, objects and arrays without managed fields: views, GpuBox) | a copy |
| anything else (a string, a ref without `toGpu`, a GpuGauge) | the compile stops |

Types, constants, static parameters, routines, thread variables and
`importc` variables are used as they are.

- The captured values are immutable: a kernel writes through pointers and
  the views that `toGpu` returns, never to a captured variable.
- A name the body declares is its own. Give a local of the body another
  name than a host variable that the same body uses. A body may declare
  templates for its own use; they see the kernel values.
- A helper template defined outside the body binds the host variables it
  names where it is defined, and the launch does not capture them. Pass
  kernel data to such templates as arguments. Nim warns when a body and an
  outside template name the same variable ("a new symbol ... has been
  injected").
- `getGpu(x, g)` receives a stand-in of the type of `x`; it selects on the
  type and returns the device value.

To give a type a device form, define the three procs:

```nim
type
  Arr = object      # host: n reals at p
    n: int
    p: ptr UncheckedArray[float]
  Dev = object      # what the kernel gets
    p: ptr UncheckedArray[float]

proc toGpu(x: Arr): Dev = ...                 # allocate or look up, copy in
template getGpu(x: Arr, g: Dev): auto = g
proc fromGpu(x: Arr, g: Dev) = ...            # copy back
```

An object that owns device memory returns a view from `toGpu`, has an
empty `fromGpu`, and declares `gpuResident`:

```nim
template gpuResident*(T: typedesc[MyDeviceObject]): bool = true
```

`onGpuQueue` accepts numbers, plain data and such types. A variable that is
copied back, such as a seq or a `Field`, stops its compile.

## What a body may call

| Callee | With a device backend |
|---|---|
| template | expands in the body |
| proc marked `{.gpuInline.}` | called; always inlined; for small arithmetic helpers |
| proc marked `{.gpuCall.}` | called; the compiler decides on inlining; for larger procs such as RNG draws |
| `importc`, `importcpp` and magic procs | called |
| any other proc | its body is copied into the kernel (`inlineProcs`, see [QEX maths in kernels](#qex-maths-in-kernels)) |

The marks come from `getOptimPragmas()` of
[`base/basicOps`](../src/base/basicOps.nim). A marked proc is compiled for
host and device under CUDA and HIP (`QEX_HD`), so its body must be device
code: no host globals, no CPU SIMD types. An unmarked proc needs no
attribute, since its body lands in the kernel; generic QEX operations work
this way.

With the CPU backend every proc is called.

## Memory

- `gpuMalloc`, `gpuFree`: device memory. `gpuMallocHost`, `gpuFreeHost`:
  pinned host memory for fast copies. With the CPU backend both are host
  memory aligned to 64 bytes.
- `gpuMemCpyToGpu`, `gpuMemCpyToCpu` copy and wait; `gpuMemCpyToCpuAsync`
  queues a copy to pinned memory behind the kernels already launched.
- Host objects keep their device copies in the table of `backend/gpumem`,
  keyed by host address. `gpuFlagsIncl` and `gpuFlagsExcl` skip copies in
  and out. An object whose flags skip copies stays alive and in place, or
  its entry is freed with `freeGpuMem`.
- With the CPU backend a `Field`, a seq of plain values and an `alignedMem`
  are their own device copies.
- Device memory named by a queued kernel stays allocated until the kernel
  has completed.
- A module frees what it allocated: `b.free` for a box it built, `ex.free`
  for every GpuHaloEx (with IPC peers it ends with a barrier: call it on all
  ranks), box fields with `gpuFree`. Halos and HaloMaps are GC objects.

## The queue

Kernels launch in order and run in order. `onGpuQueue` returns before its
kernel completes; `gpuWaitAsync()` waits for all queued work, and the reads
of the device sums wait as well.

With OpenMP offload:

- An `onGpu` kernel waits for the queue where it holds work and runs as a
  target without `nowait`, which completes at its launch. `gpuWaitAsync`
  skips its task wait outside threads blocks when nothing was queued since
  the last wait.
- A wait inside a `threads:` block covers the kernels queued in that block
  only: call `gpuWaitAsync()` before a block whose kernels read what kernels
  queued before it write.
- An `onGpuQueue` or `onGpuNowait` kernel is queued when the kernel reads
  numbers and pointers from outside only. A kernel that reads an object (a
  view with several fields, an array) completes at its launch, as an
  `onGpu` kernel: icx reads a captured object from the stack of the launch
  when the kernel runs. The launch decides on the typed kernel, after the
  macros of the body have replaced their arguments: `pickB(so, j, C)` of
  stagGpu counts as reads of `so0`, `so1`, .... Read pointers and numbers
  in the kernels that should overlap with host work.

## OpenMP offload

icx compiles a proc that launches a kernel for the device as well, and its
target regions have rules of their own. Both errors below pass the Nim
phase and every CPU build.

- Host SIMD arithmetic directly in the body of a proc that launches a
  kernel (the host reference of a test, `simdMax(-norm2(a[0]))`) stops the
  compile:

      error: always_inline function '_mm512_setzero_pd' requires target
      feature 'avx512f', but would be inlined into function '...' that is
      compiled without support for 'avx512f'

  Put such code in a proc of its own that launches no kernel, or in a
  `threads:` block.
- The address of a member of a struct reached through a pointer cast from
  an integer, `&(*((T*)(i))).m` as Nim writes `cast[ptr T](i)[].m`, is
  rejected in a target region:

      error: expected addressable lvalue in 'map' clause

  `[0]` of an UncheckedArray gives the same error. Bind the pointer to a
  local first, as the lane access of GpuHaloView does:

  ```nim
  (let hvP = cast[ptr T](if e[] div V < x.n: cast[int](x.f) + (e[] div V)*sizeof(T)
                         else: cast[int](x.h) + (e[] div V - x.n)*sizeof(T));
   hvP[][asSimd(e[] mod V)])
  ```

## The CPU backend

The CPU backend is the development platform and a target of its own.

- An `onGpu` kernel runs in a `threads:` block, or in the calling team, on
  whole SIMD sites. A launch outside a `threads:` block opens one, which
  costs 2 to 5 us of host time with 4 to 16 threads; inside one the team
  meets at a barrier.
- `-d:gpuSimd=false` runs every kernel lane by lane through the views of
  lanes, the code path of the devices: `siteLanes(V)` is 1, and boxes are
  boxes of lanes. Every lane store reads and rewrites its SIMD vector, so a
  host thread takes whole groups of 16 lanes in forBox and forLocal and
  whole outer sites in the RNG fills. The lane build is the reference of
  the SIMD forms, equal bit for bit where the compiler keeps the order of
  the arithmetic and `fmadd` rounds once. It reads lanes of SIMD storage
  one element at a time: at 16^4 on a Xeon E5-2687W v2 (8 threads, 16
  lanes) the gauge action took 10.3 ms lane by lane and 2.8 ms with SIMD
  sites. The link update with QEX's scalar `expAH` took 15.8 and 5.0 ms.
- The staggered operator with links of 18 or 14 reals and the update of its
  CG compute on hardware vectors, for one system and for several at once.
- `fmadd` of vectors is the fused instruction where the C target has it
  (`-march=native` on a host with FMA). Without the instruction the vectors
  round twice and the numbers, through libm, once.
- Device memory is host memory, every kernel completes at its launch, and
  every halo message uses QMP.
- GpuGauge with SIMD sites needs `V = VLEN` (its halos hold `DColorMatrixV`);
  `newGpuGauge` of another `V` does not compile.
- `newLayout` raises ValueError when an inner geometry it is given holds
  other lanes than `V` ("inner geometry ... holds 16 lanes, the layout 8");
  before, a test layout of 16 lanes in builds of 8 had half the outer sites
  its views counted, and kernels read halo storage for local lanes.
- A rank has an origin of odd parity where a split direction has an odd
  local extent. Only a direction that is not vectorized can have one: with
  8 lanes in 4 dimensions (lattice 4,4,4,6 split in t over 2 ranks), with 1
  lane, in 5 dimensions. `makeHaloLayout` builds right tables there. A tree
  without that fix gives every user of those tables wrong results on such
  layouts, and no error. On 4,4,4,6 over 2 ranks with 8 lanes GpuGauge's
  `actionA` was off by 5.0e-3 relative and its `forceA` by 0.596
  (|dF|^2/|F|^2), and `plaqSum` gave -0.978 against -28.906. The first
  solve of `bestagres` and of `staghmcgpu -check` ran past 600 s. Test new
  code on such a layout; the box tests of taccel take local extent 3 at 2
  and 4 ranks and local extent 1 at 4 ranks, in the first direction where
  it is not vectorized.
- Every backend checks the rules of this page on captures and callees. A
  host pointer reached through plain data compiles here and fails on a
  device.

With SIMD sites the field kernels run at the speed of the same site code
in a `threads:` block. Time of the field code over the time of the array
kernels it replaced, the fastest mean of pass 2 of `begauge` and `behyp`
over two or three jobs, on Crux (two EPYC 7742, CCE 21, 4 lanes):

| Kernel | 24^4 on 32 ranks of 4 threads | 16^4 on 1 rank of 16 threads |
|---|---|---|
| gauge action | 0.33 | 0.41 |
| plaquettes | 0.25 | 0.31 |
| gauge force | 0.31 | 0.49 |
| norm2 of the momenta | 0.66 | 0.08 |
| link update | 0.50 | 0.49 |
| halo update of the links (the box against the old exchange) | 1.29 | 10.2 |
| random momenta | 1.69 | 1.90 |
| gaussian vectors | 1.44 | 1.43 |
| HYP smear | 1.07 | 1.21 |
| HYP force | 0.75 | 0.73 |
| reunit | 0.43 | 0.35 |

A trajectory of `staghmcgpu_sh` at 24^4 on 32 ranks takes 0.912 (double
precision) and 0.897 (mixed) of its time before, and 0.917 at 16^4 on one
rank; against `staghmc_sh`, which computes on host fields, 1.11 at 24^4 on
32 ranks (1.21 before) and 0.385 on one rank. The rows above 1:

- HYP smear: with every direction split the box at 24^4 on 32 ranks has
  7168 sites that compute, 2.77 times the 2592 local outer sites. Levels 1
  to 3 on it take 2.245 s per trajectory against 2.378 s before. The smear
  loses through fill, which gives 6720 lanes of each level field the values
  of their owners (0.33 s per trajectory, 10% of the smear), and through
  its share of the box exchange. On one rank fill copies 16016 halo sites
  per field, 0.47 s per trajectory at 16^4. Per trajectory at 24^4 on 32
  ranks the HYP smear takes 3.162 s against 2.872 s before, the HYP force
  5.001 s against 6.501 s.
- Halo update: QEX's Halo.update of the box with its site gather. At 24^4 on
  32 ranks it runs once per link update, 84 times and 0.81 s per
  trajectory, 9.7 ms per call against 7.2 ms for the old exchange: 60% of
  it the lane gather with its messages, 35% the site part, 5% the fill of
  the mixed lanes. The box replaces the exchanges of HYP and of the thin
  links, and all exchanges together take 1.23 s per trajectory against
  0.71 s. On one rank the old exchange had nothing to do; the box fills
  its copies, 8.4 ms at 24^4.
- RNG fills: each lane store rewrites the whole vector of its outer site
  ([Views](#views)), and the draws are scalar in both forms.

Memory per rank grew by 9% at 24^4 on 32 ranks and by 54% on one rank,
where the box fields of HYP hold 32400 sites for 16384 local outer sites.

On a Xeon E5-2687W v2 (8 threads, AVX, 16 lanes) at 16^4 on one rank `fill`
of the HYP levels is 17% of the smear and 8% of the force, with 5904 of the
10000 sites of the box copies. Lane by lane the HYP smear and force take
1.67 and 1.8 times the array kernels there: both read the same elements of
SIMD storage, and the field code calls QEX's generic procs
(`projectUderiv`, `projectTAH`) once per lane where the array kernels
unroll their maths.

## Speed on devices

Measured on PVC (Sunspot), MI300X, H100, GB300 and GH200 (JLSE) and MI300A
(Tuolumne), with the field kernels of the library against the hand written
array kernels they replaced (frozen in `backend/examples`, timed by
`begauge` and `behyp`): both forms in turn, `-reps:50`, the mean of the
second pass, with the device in its sustained state ([GPU
backends](gpu_backends.md#timing-on-devices)). GB300 and GH200 ran 8 lanes
with `simd:""` ([GPU backends](gpu_backends.md#gb300-and-gh200)). A PVC
tile runs at its power limit of 215 W, where its clock falls to 1100 to
1300 of 1600 MHz; one tile of a card ran with the other idle.

### Field code against the array kernels

Time of the field code over the time of the array kernel, 32^4 on one
device:

| Kernel | PVC, SYCL | PVC, OpenMP offload | MI300X, HIP | MI300A, HIP | H100, nvcc | H100, clang CUDA | GB300, nvcc | GH200, nvcc |
|---|---|---|---|---|---|---|---|---|
| gauge action | 0.70 | 0.69 | 0.86 | 0.59 | 0.93 | 1.00 | 0.83 | 0.82 |
| plaquettes | 0.66 | 0.69 | 0.98 | 0.70 | 0.94 | 1.00 | 0.83 | 0.86 |
| gauge force | 0.64 | 0.67 | 0.43 | 0.41 | 0.34 | 0.49 | 0.98 | 0.36 |
| norm2 of the momenta | 0.75 | 0.76 | 1.02 | 0.99 | 1.00 | 1.01 | 1.10 | 1.00 |
| link update | 0.92 | 0.93 | 1.00 | 1.00 | 1.00 | 1.06 | 0.96 | 1.00 |
| random momenta | 1.07 | 1.06 | 0.97 | 0.99 | 1.01 | 0.99 | 1.00 | 1.01 |
| gaussian vectors | 1.00 | 0.98 | 0.99 | 1.00 | 0.99 | 0.96 | 1.00 | 0.98 |
| HYP smear | 1.04 | 1.07 | 0.97 | 0.95 | 0.90 | 0.91 | 0.84 | 0.92 |
| HYP force | 0.92 | 1.06 | 0.98 | 0.98 | 0.86 | 0.87 | 0.81 | 0.85 |
| reunit | 0.95 | 1.00 | 0.67 | 0.19 | 0.68 | 0.65 | 1.01 | 0.81 |

The gauge force runs in forLocal's order without a branch on the
direction ([Loops on the box](#loops-on-the-box)). On MI300A the link
update kernel, the same in both forms, takes about 0.63 or 0.84 ms per call
within one run, and single runs at 32^4 gave 0.84 to 1.13. With OpenMP
offload reunit takes 0.89 of the time of its array kernel at 32^4 with
`IGC_DisableRecompilation=1`, and 1.00 without the variable, where IGC
compiles it a second time.

Field code, ms per call at 32^4 on one device:

| Kernel | PVC, SYCL [ms] | PVC, OpenMP offload [ms] | MI300X, HIP [ms] | MI300A, HIP [ms] | H100, nvcc [ms] | H100, clang CUDA [ms] | GB300, nvcc [ms] | GH200, nvcc [ms] |
|---|---|---|---|---|---|---|---|---|
| gauge action | 2.185 | 2.315 | 0.760 | 0.958 | 0.622 | 0.580 | 2.908 | 0.479 |
| gauge force | 5.234 | 5.505 | 2.047 | 2.362 | 1.333 | 1.459 | 15.03 | 1.269 |
| link update | 1.789 | 1.792 | 0.578 | 0.843 | 0.589 | 0.623 | 6.424 | 0.495 |
| HYP smear | 28.62 | 29.78 | 9.435 | 11.68 | 8.130 | 8.031 | 68.51 | 7.260 |
| HYP force | 67.25 | 78.1 | 25.16 | 31.84 | 19.80 | 19.69 | 198.1 | 18.06 |
| reunit | 1.83 | 1.906 | 0.524 | 0.653 | 0.561 | 0.570 | 7.221 | 0.512 |

Against the limits:

- H100 (nvcc and clang, ncu): the gauge action, plaquettes, link update,
  norm2 and the TAH kernel of the HYP force move their data at 82 to 93% of
  the HBM peak of 3350 GB/s. Measured while four of them still had
  branches, the HYP smear levels and the force levels ran at 35 to 76% of
  it and at 19 to 38% of the FP64 peak, with 160 to 255 registers and 12 to
  17% occupancy: neither limit. The gauge force with the branch and 18
  products read 2.5 GB per call in forLocal's order and ran at 26 to 31% of
  the FP64 peak.
- PVC (SYCL), with every load counted: the gauge force in forLocal's order
  with 18 products and the HYP smear load at about 120% and the HYP force
  at 97% of the HBM peak of a tile (1640 GB/s), the loads above 100% served
  by the L2 cache; the link update moves its data at 61%. The power limit
  holds the clock below its maximum.
- MI300A: the link update moves 1728 B per site at 2.23 TB/s at 32^4, 42% of
  the HBM peak and 60% of the triad of the device.
- GB300 (nvcc and clang, Nsight Compute at 16^4): the kernels with products
  run at 85 to 96% of the FP64 pipe, and field over array follows the FP64
  instructions they issue ([Rules](#rules)). The gauge force issues 2108 per
  link against 2201 and takes 0.98 of the time of the array kernel.
- GH200 is bound by bandwidth (its kernels at 17 to 59% of the FP64 pipe).
  The gauge force with the branch moved 1813 DRAM bytes per site at 16^4 in
  forLocal's order, 3843 direction major, and the array kernel 4867.
  setLinks before this work moved 726 MB in 218 us, 3.33 TB/s, the
  bandwidth of the device.

### HYP kernel by kernel

Time of the field kernel over the time of the array kernel, median device
time per launch at 32^4 (rocprofv3 on MI300X and MI300A, nsys on H100);
level 1 of the array force is two kernels:

| Kernel | MI300X, HIP | MI300A, HIP | H100, nvcc | H100, clang CUDA |
|---|---|---|---|---|
| smear level 1 | 0.97 | | 1.05 | 1.01 |
| smear level 2 | 0.99 | | 0.87 | 0.92 |
| smear level 3 | 0.93 | | 0.90 | 0.89 |
| force level 3 | 0.85 | | 0.92 | 0.90 |
| force level 2 | 0.89 | | 0.97 | 0.97 |
| force level 1 | 1.08 | | 0.85 | 0.83 |
| force thin links | 0.90 | | 0.80 | 0.83 |
| force TAH | 1.06 | | 0.66 | 0.78 |
| smear, all levels | 0.97 | 0.93 | 0.92 | 0.93 |
| force, all kernels | 0.98 | 0.98 | 0.86 | 0.87 |

On PVC (unitrace) the four kernels without branches take 0.97 to 1.03 of
their time with them. Every HYP kernel has one IGC compile attempt and no
private memory there. With SYCL the force kernels of levels 3, 2 and 1
spill 512, 512 and 768 B per hardware thread and the thin links 1280 B (the
array kernels 2560 B in two of them); with OpenMP offload the thin links
spill 896 B and the others none.

### Trajectories

Time per trajectory of the field code over the time of the same program
before this work, pairs of runs in turn, one device:

| Device, backend | staghmcgpu_sh 24^4 mixed | staghmcgpu_sh 24^4 double | eightFlavorSMGgpu, 24^4 on PVC, 16^3 x 32 elsewhere | staghmcgpu 24^4 |
|---|---|---|---|---|
| PVC (one tile), SYCL | 0.969 | 0.984 | 0.952 | 0.962 |
| PVC (one tile), OpenMP offload | 0.995 | 0.991 | 0.974 | 0.980 |
| MI300X, HIP | 0.949 | 0.974 | 0.955 | 0.956 |
| MI300A, HIP | 0.945, 0.956 | 0.980, 0.975 | 0.940, 0.955 | 0.926, 0.926 |
| H100, nvcc | 0.931 | 0.950 | 0.950 | 0.957 |
| H100, clang CUDA | 0.954 | 0.966 | 0.969 | 0.974 |
| GB300, nvcc | 0.863 | 0.911 | 0.942 | 0.996 |
| GH200, nvcc | 0.929 | 0.947 | 0.950 | 0.964 |

MI300A gives its two passes; there `eightFlavorSMGgpu` and `staghmcgpu`
(double precision; mixed 0.896 to 0.913) ran with the code before setLinks
loaded from the array, a change that does not show in the time of setLinks
on MI300A. GB300 with clang CUDA gives the ratios of nvcc within 0.001. On
one PVC tile at 16^4, 24^4 and 32^4 the programs take 0.951 to 0.987 with
SYCL and 0.974 to 1.008 with OpenMP offload, where `staghmcgpu_sh` takes
1.004 to 1.008 at 16^4 and 32^4 ([The slower rows](#the-slower-rows)).

On two devices: PVC 0.946 to 0.970 with SYCL and 0.968 to 1.003 with
OpenMP offload (both tiles of a card, `staghmcgpu_sh` mixed and
`eightFlavorSMGgpu` at 24^4 and 32^4), MI300X 0.964 (`staghmcgpu_sh`
mixed) and 0.979 (`eightFlavorSMGgpu`), H100 0.951 and 0.964 with nvcc and
0.968 and 0.977 with clang. On four MI300X 0.912 and 0.985, with 4.5%
between the rounds of the first. On four MI300A, with the code before the
change of setLinks, `staghmcgpu_sh` at 24^3 x 96 takes 0.973 to 0.991 and
`eightFlavorSMGgpu` at 24^3 x 48 0.953 to 0.971.

The results agree with those before to rounding: in double precision H to
4e-12 relative and the plaquette to 4e-14, with mixed precision dH to
2.1e-5, the check files of `tests/extra/tstaghmc_sh` and `teightFlavorSMG`
to 3.5e-13.

### The slower rows

- H100, nvcc, plaquettes 1.180 and gauge action 1.106 at 24^4 (0.944 and
  0.926 at 32^4): the field kernels run one thread per site (2592 blocks of
  128 threads, 168 registers), the array kernels 162 blocks whose threads
  loop over 16 sites (255 registers); the plaquette kernel took 210 against
  180 us. The queued siteRed moved the two rows by 0.01. With clang the
  kernels take about the same time (1.035 and 1.014). On 2 H100 at 32^4,
  with half the volume per device, the action takes 1.16 to 1.22 and the
  plaquettes 1.19 to 1.24 with both compilers.
- H100, clang, link update 1.050 and 1.057 at 24^4 and 32^4: `expUpdate`
  compiles to 224 registers, the array kernel to 163, so an SM holds 2
  blocks of 128 threads in place of 3, and the kernel takes 610 against 580
  us at 32^4. nvcc compiles both to 164 registers, and they take the same
  time. A register limit for this one kernel would be needed; `qexFor` sets
  `__launch_bounds__(128)` only.
- GB300, norm2 of the momenta 1.07 to 1.10 with nvcc (0.073 against 0.068
  ms per call at 24^4): the field kernel executes 76 FP64 instructions per
  site against the 72 DFMA of the array kernel, and GB300 is bound by FP64
  instructions. The 4 more are the sums of the 4 links of a site. The
  reduction takes `inorm2` of the site, which adds the square of each real
  to the sum of the site with one multiply add. With norm2 of each complex
  element first (|z|^2 = re re + im im, then an add) the kernel had 112
  instructions, 36 DFMA, 36 DMUL and 40 DADD, and took 1.37 to 1.58 of the
  array kernel. The other devices are bound by memory and took the same
  time with both forms.
- PVC, random momenta 1.06 to 1.13 on one tile with both backends: the
  fill kernel has the instructions, the 68 to 69 loads, the 27 stores and
  the absence of spill of the array kernel, and takes 1168 against 1043 us
  (SYCL, 32^4). The order in which the threads take the lanes differs; the
  cause is open.
- PVC, OpenMP offload, HYP smear 1.07 and force 1.06 at 32^4 (SYCL 1.04
  and 0.92): with the branches level 1 of the force as one kernel took 1.15
  of the array's two kernels (397 loads against 228 and 118, no spill in
  either) and level 2 of the smear 1.09. Level 1 split in two kernels took
  4 to 7% less time for the whole force in an earlier measurement. In
  `staghmcgpu_sh` at 32^4 on one tile the HYP smear takes 1.10 and the
  force 1.05 of their time before, 109 ms more per trajectory together,
  and the gauge force 0.75, 65 ms less.
- MI300X, HYP force at 32^4: level 1 1.08 and TAH 1.06 per kernel (1.02
  and 0.97 at 24^4), the force as a whole 0.98. The code of the TAH kernel
  did not change, and its time moved by 10% between two runs.
- HYP smear inside the HMC programs: its timer also holds the two setLinks
  launches after each smear, and the first call, which sets up the box
  (before this work outside the timer). With setLinks through the views of
  the box a call took 3.499 against 3.331 ms on one H100 with nvcc. With
  setLinks from the array of the field ([Loops on the
  box](#loops-on-the-box)) the smear per call takes 0.92 to 0.93 of its
  time before on one H100 and 1.00 on two, 0.93 to 1.03 on one MI300X (the
  runs before this work differ by 4% between jobs), and on MI300A the smear
  with its two setLinks launches 0.91 to 0.93. On PVC the timer per
  trajectory of `staghmcgpu_sh` at 32^4 takes 1.06 (SYCL) and 1.10 (OpenMP
  offload) of its time before, where `behyp` gives 1.04 and 1.07.

### Rules

- **The order of the sites** ([Loops on the box](#loops-on-the-box)): in
  forLocal's order the directions of 16 lanes share the loads of their
  neighbors in the caches: with one kernel text the gauge force at 32^4
  took 1.97 ms in that order against 3.17 ms direction major on H100 with
  nvcc. A field kernel takes over the launch of the kernel it replaces, or a
  better one: range, order table, sub-group size.
- **No branch on the field index** in a body of forBox or forLocal ([Loops
  on the box](#loops-on-the-box)): take the directions by arithmetic,
  `nu = k + ord(k >= mu)`. On GB300 the branch `if nu != mu` made the gauge
  force 1.44 times the array kernel, 1.09 without it, and on H100 the four
  HYP kernels without branches take 0.82 to 0.93 of their time with them.
- **Copies from the array of the field** ([Loops on the
  box](#loops-on-the-box)): a kernel that only copies local data reads
  them from the array. Through the views of the box setLinks took 397.5
  against 277.8 us per launch on H100 with nvcc.
- **Fields of one allocation**, never arrays of views picked at run time
  ([Views](#views)): on PVC with OpenMP offload the gauge force of an early
  form went from 1.60 / 1.73 / 1.49 to 1.05 / 1.20 / 1.11 of the array
  kernel at 16^4 / 24^4 / 32^4, and the HYP smear with SYCL from 1.10 /
  1.25 / 1.09 to 1.03 / 1.02 / 1.03 (the array kernels timed right after
  host work: these ratios are up to 17% too high for the field code).
- **Sub-groups of 16** for kernels that hold more than two matrices at a
  time ([Loops on the box](#loops-on-the-box)).
- **Few live matrices** and **staple terms under conditions**
  ([QEX maths in kernels](#qex-maths-in-kernels)).
- **Read views** for the operands of products ([Views](#views)).
- **One site per device thread** for sums: siteRed launches one lane per
  thread and queues its kernel ([Reductions](#reductions)).
- **Run time directions.** Static directions (the body expanded under
  `case mu`) gave the gauge force with SYCL the time it has with run time
  directions, and made it slower with OpenMP offload. They cost 200 s of
  Nim phase for seven kernels, and the OpenMP offload build of a program
  with one such kernel took 45 minutes.
- **Loops over matrix indices with `forO`.** amdclang leaves a loop
  `for i in 0..<n` of QEX's maths rolled over a copy of the matrix, also
  with `STATIC_UNROLL=1`, which unrolls only `forO`: on MI300A the
  `projectTAH` and `expAH` field kernels kept 152 B in private memory and
  took 1.05 to 1.13 and 1.27 to 1.58 times their array kernels. With
  `trace`, `norm2` and `inorm2` of `maths/matrixConcept` written with `forO`
  they take 0.89 to 1.00 and 0.99 to 1.00.
- **clang CUDA needs `STATIC_UNROLL=1`** for field code
  ([GPU backends](gpu_backends.md#cuda-with-clang)); nvcc unrolls by itself.
- **Lanes innermost.** With one lane per site (`V = 1`) a thread of a field
  kernel reads the 144 contiguous bytes of a link where the array kernels
  read one real per thread: on GH200 the field statements over all links
  (the link copy, zeroing, the momentum step `p -= f`) took 2.2 to 4.6 times
  the array kernels, on GB300 about 2 times. With `V = 8` and `simd = ""`
  they coalesce as on PVC ([GPU backends](gpu_backends.md#gb300-and-gh200)).
- **FP64 instructions on GB300.** nvcc and clang fuse QEX's 3x3 products
  completely (90 DFMA and 18 DMUL, the 108 FP64 instructions of the array
  form), and the kernels with products run at 85 to 96% of the FP64 pipe,
  so field over array is the ratio of the FP64 instructions that the warps
  issue. Per site (Nsight Compute, 16^4): the gauge force 8432 against 8804
  and 0.979 to 0.984 of the time, the link update 3540 against 3648 and
  0.958 to 0.965, norm2 76 against 72 and 1.07 to 1.10. A branch on the
  field index raises the count of warp instructions above that of thread
  instructions ([Loops on the box](#loops-on-the-box)).
- Keep the code of a stencil direction in templates over small `gpuInline`
  procs. With the hops of the staggered operator as procs, clang merged the
  local and halo branches of a kernel and used four times the registers on
  MI300X.
- Pass loop bounds to kernel templates as expressions. A template that
  captured a copy of a bound changed the index arithmetic of a device
  kernel.
- Use `gpuCall` for large procs. Forced inlining of the RNG draws made the
  clang kernels 12 to 33% slower.
- Write a product that two code paths must round alike with `fmadd`. A
  compiler that contracts one path and not the other lets halo copies drift
  from their owners.
- Write `a*y + b*x` as `fmadd(a, y, b*x)` where results should not depend
  on the compiler. clang, nvcc and icpx chose which product to fuse by the
  code around the kernel: moving the staggered hop from an older launch to
  `onGpu` changed the CG residuals in the last bits.
- A kernel reads its captured values in place, as locals of the launch.
  Copies at the start of a kernel made nvcc hold them in ordinary registers
  and the staggered hop 2.5 to 4% slower on H100 and GH200.
- A copy to the host that waits costs 7 to 11 us after a kernel; queue it
  behind the kernels with `gpuMemCpyToCpuAsync` and wait once.
- At 16^4 on one device the host time of each launch shows in the time of
  the solver. Launches have profile timers only when built with
  `-d:gpuLaunchTimers`; on PVC and GB300 the timers took 1 to 2% of the
  time of the staggered operator.
- One atomic add per term to few slots makes short kernels wait; give
  `SumX` enough slots or use the fixed order there.

### Build time

Nim phase of `staghmcgpu_sh`, one build at a time, with the field code
before the last changes to the gauge force, HYP and setLinks kernels (the
sites built the code of this page several at a time):

| Backend, host | before this work [s] | field code [s] |
|---|---|---|
| SYCL (Sunspot) | 182 | 208 |
| OpenMP offload (Sunspot) | 189 | 216 |
| CUDA, nvcc (JLSE, Xeon 8468) | 174 | 200 |
| CUDA, clang, `STATIC_UNROLL=1` (JLSE, Xeon 8468) | 176 | 341 |
| HIP, `STATIC_UNROLL=1` (JLSE, EPYC 9654) | 202 | 353 |
| CPU backend (Crux, EPYC 7742) | 314 | 301 |

The Nim phase peaks at 5.0 to 5.1 GB without `STATIC_UNROLL=1` and at 5.9
to 6.0 GB with it (4.9 GB before); the code of this page, built 12 at a
time on JLSE, peaks at 4.9 GB with nvcc and at 5.7 GB with HIP and with
clang CUDA. The device compile of the CUDA and HIP builds takes the time
it took before (160 to 175 s); the device builds of SYCL and OpenMP offload
grew from 617 to 677 s and from 896 to 978 s. The kernel code in the
program grew by 5.5 to 6.7% with HIP and shrank by 12 to 13% with CUDA.

## Validation

Before a new kernel goes to a device:

1. Run it with the CPU backend at 1 and 2 ranks, with SIMD sites and lane
   by lane (`-d:gpuSimd=false`), and once with one lane per site
   (`vlen:1 simd:""`), where a site is a SIMD type of one lane; code that
   depends on the rank layout also at 4 ranks on a grid split in two
   directions, and on a layout with a vectorized split direction and one
   with an odd local extent in a split direction that is not vectorized.
   `tests/base/tongpu` and `tests/base/tgpumem` cover the construct,
   `tests/base/taccel` the box.
2. Make the test fail without the change it tests (a broken table entry, a
   missing `fill`, an exchange after the kernel) and see it fail.
3. Run the Nim phase for each device backend on any machine:
   `nimargs:'@["-d:Backend=CUDA","--compileOnly"]'` in the configuration,
   and once with one lane per site (`vlen:1 simd:""` with CUDA), which takes
   the paths that only `V = 1` instantiates.
4. Look in the generated C of each backend for OpenMP pragmas at file scope
   (brace depth 0: a launch outside a proc), in the kernels of CUDA and
   HIP for calls of procs without `QEX_HD`, and for a module variable that
   a generated file uses without declaring it. Nim declares a variable of
   another module in a file only for a use in Nim code, so a variable
   named only inside an `emit` stays undeclared: a module whose only SYCL
   launches were queued named the queue only in the emit of the launch,
   and icpx stopped with "use of undeclared identifier
   'gpuQ_u0__OOZbackendZsyclbe'". The queued launch of syclbe takes `addr
   gpuQ` in Nim code for this.
5. Run the programs that instantiate a changed generic kernel
   (`tests/extra/tstaghmc_sh`, `tests/extra/teightFlavorSMG`): a build
   alone does not show a call dropped under `when compiles`.
6. Build the exact commit that goes to the device.

Only a device build finds:

- the constant captures of SYCL, CUDA and HIP kernels: a loop `for e in
  x[0]` over a captured array in a generic proc stopped icpx with
  "assigning to 'NI *' (aka 'long *') from 'const NI *' (aka 'const long *')
  discards qualifiers";
- calls of host functions in CUDA and HIP device code;
- the OpenMP offload errors of [OpenMP offload](#openmp-offload);
- a var parameter that a copied proc turns into a pointer without a value
  (nan with OpenMP offload, a kernel that never returned with SYCL);
- private memory, spills and compile attempts, and the speed.

Then compare with the results of before bit for bit where the order of the
arithmetic is unchanged, to rounding where it changes (lane by lane and on
devices), and time against the bandwidth or flop limit of the device.
