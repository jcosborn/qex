## The generators of a host RNG field on the GPU, stored like a field of a
## SIMD layout lo of V lanes as RNGFieldV: 32-bit word w of the generator
## of site k at (k div V)*W*V + w*V + k mod V, W words per generator.  Site k draws the
## numbers of the host generator at its coordinates, so the fills below
## give field views of lo the numbers that the host fills give fields of
## lo.  Works for generators of plain data whose draws are inline procs,
## which then compile for the device: RngMilc6, MRG32k3a, Philox4x64,
## Threefry4x64.
import qex
import backend/[accel, cgfield]

type RngGpu*[V: static int; R] = object
  lo*: Layout[V]
  s*: ptr UncheckedArray[uint32]  # [n div V][W][V]

# RngFuel, the RngMilc6 of FUELCompat: its gaussian keeps the second draw of a
# pair in the generator and is no device proc, and its host u1 draws a gaussian
const noFuel = "rng/rngGpu has no kernels for RngFuel (RngMilc6 with FUELCompat)"

proc upload*[V: static int; R](g: RngGpu[V,R]; r: Field[1,R]) =
  ## the generators of r to g, site k of g.lo from the generator of its
  ## coordinates
  doAssert r.l.rankGeom == g.lo.rankGeom, "the RNG field needs the rank grid of the layout"
  let n = g.lo.nSites
  var h = newSeq[uint32](rngWords(R)*n)
  let hp = cast[ptr UncheckedArray[uint32]](addr h[0])
  for k in 0..<n: rngStore(hp, V, k, r[r.l.rankIndex(g.lo.coords, k).index])
  gpuMemCpyToGpu(g.s, hp, h.len*sizeof(uint32))

proc download*[V: static int; R](g: RngGpu[V,R]; r: Field[1,R]) =
  ## the generators of g to r
  doAssert r.l.rankGeom == g.lo.rankGeom, "the RNG field needs the rank grid of the layout"
  let n = g.lo.nSites
  var h = newSeq[uint32](rngWords(R)*n)
  let hp = cast[ptr UncheckedArray[uint32]](addr h[0])
  gpuMemCpyToCpu(hp, g.s, h.len*sizeof(uint32))
  for k in 0..<n:
    let a = rngLoad(hp, V, k, R)
    copyMem(addr r[r.l.rankIndex(g.lo.coords, k).index], unsafeAddr a, sizeof(R))  # RNGs other than RngMilc6 lack :=

proc newRngGpu*[V: static int; R](lo: Layout[V]; r: Field[1,R]): RngGpu[V,R] =
  ## the generators of r on the device, for fields of lo
  when R is RngFuel: {.error: noFuel.}
  result.lo = lo
  result.s = cast[ptr UncheckedArray[uint32]](gpuMalloc(rngWords(R)*lo.nSites*sizeof(uint32)))
  result.upload r

proc upload*[V: static int; R](g: RngGpu[V,R]; r: RNGFieldV[V,R]) =
  ## the generators of r to g, a copy
  gpuMemCpyToGpu(g.s, addr r.s[0], r.s.len*sizeof(uint32))

proc download*[V: static int; R](g: RngGpu[V,R]; r: RNGFieldV[V,R]) =
  ## the generators of g to r, a copy
  gpuMemCpyToCpu(addr r.s[0], g.s, r.s.len*sizeof(uint32))

proc newRngGpu*[V: static int; R](r: RNGFieldV[V,R]): RngGpu[V,R] =
  ## the generators of r on the device
  when R is RngFuel: {.error: noFuel.}
  result.lo = r.l
  result.s = cast[ptr UncheckedArray[uint32]](gpuMalloc(r.s.len*sizeof(uint32)))
  result.upload r

proc free*[V: static int; R](g: var RngGpu[V,R]) =
  gpuFree(g.s)
  g.s = nil

template fill[V: static int; R](g: RngGpu[V,R]; x: GpuField; fn: untyped) =
  ## fn(x{i + j l}, a) for each lane i of g.lo in its generator a, for the
  ## fields j of x in turn: x holds fields of g.lo, l lanes each, one after
  ## the other.  QEX's site fills draw the numbers of the host fills.  A
  ## device thread takes a lane, a host thread whole outer sites (`{}`
  ## stores a lane of a SIMD site through the whole vector).
  block:
    const L = when backendIsGpu: 1 else: V
    let l = g.lo.nSites
    let k = x.d.n div g.lo.nSitesOuter
    doAssert k > 0 and k*g.lo.nSitesOuter == x.d.n, "rngGpu: the view holds fields of the layout of the generators"
    let m = l div L
    let s = g.s
    let y = x
    onGpu(m):
      for o in gpuRange(m):
        for c in 0..<L:
          let i = o*L + c
          var a = rngLoad(s, V, i, R)
          for j in 0..<k: fn(y{i + j*l}, a)
          rngStore(s, V, i, a)

proc randomTAH*[V: static int; R, T](g: RngGpu[V,R]; x: GpuField[V,T]) =
  ## x as randomTAH of its fields of 3x3 matrices: for momenta the linkField
  ## of a GpuGauge, its 4 directions at each site in turn as randomTAH of 4
  ## fields
  g.fill(x, randTah3)

proc gaussian*[V: static int; R, T](g: RngGpu[V,R]; x: GpuField[V,T]) =
  ## x as gaussian of its fields
  g.fill(x, gaussian)

proc u1*[V: static int; R, T](g: RngGpu[V,R]; x: GpuField[V,T]) =
  ## x as u1 of its fields of complex numbers
  g.fill(x, u1)
