import testutils
import qex, physics/qcdTypes
import backend/[accel, cgfield], rng/rngGpu

# RNGFieldV: site i of its layout holds and draws with the generator that
# newRNGField gives the site of the same coordinates.  Fields of the layout of
# the RNGFieldV and of a one-lane layout draw the numbers of newRNGField, the
# generators exactly, the gaussians to rounding: the two layouts compute them
# in different code, which -ffast-math may contract or vectorize differently.

qexInit()
let lat = latticeFromLocalLattice([4,4,4,8], nRanks)
let lo = lat.newLayout
let l1 = lo.physGeom.newLayout(1, lo.rankGeom)
const seed = 987654321

proc near(x, y: Field; eps: float): bool =
  ## |x-y|^2 <= (8 eps)^2 max(1, |x|^2, |y|^2) for numbers drawn with
  ## precision eps, far below the difference of a site or stream mismatch
  var d, a, b = 0.0
  threads:
    let t = norm2(x - y)
    let u = x.norm2
    let v = y.norm2
    threadMaster:
      d = t
      a = u
      b = v
  d <= (8*eps)*(8*eps)*max(1.0, max(a, b))

proc sameGenerators(rv: RNGFieldV; r: Field): int =
  ## sites of rv whose generator or coordinates differ from those of r
  for i in rv.l.sites:
    let q = r.l.rankIndex(rv.l.coords, i)
    var ok = q.rank == myRank and rv[i] == r[q.index]
    for d in 0..<rv.l.nDim:
      ok = ok and r.l.coords[d][q.index] == rv.l.coords[d][i]
    if not ok: inc result

template checkSites(R: typedesc) =
  var r = lo.newRNGField(R, seed)
  var rv = lo.newRNGFieldV(R, seed)
  var r1 = l1.newRNGField(R, seed)
  var rv1 = lo.newRNGFieldV(R, seed)
  var v, vv = lo.ColorVector()
  var w, ww = l1.ColorVector1()
  var g: R
  let eps = float(epsilon(typeof(gaussian(g))))  # RngMilc6 draws float32
  check sameGenerators(rv, r) == 0
  threads:
    v.gaussian r
    vv.gaussian rv
    w.gaussian r1
    ww.gaussian rv1
  check near(v, vv, eps)
  check near(w, ww, eps)
  check sameGenerators(rv, r) == 0
  check sameGenerators(rv1, r1) == 0

type Padded = object  # 9 bytes of numbers in 16
  a: uint64
  b: uint8

suite "RNGFieldV sites":
  test "RngMilc6": checkSites(RngMilc6)
  test "MRG32k3a": checkSites(MRG32k3a)
  test "Philox4x64": checkSites(Philox4x64)
  test "Threefry4x64": checkSites(Threefry4x64)
  test "no generator with padding bytes": check not compiles(rngWords(Padded))

# RngGpu: the fill kernel gives field views at each lane, with QEX's site
# fills, the numbers of the host fills of an RNGFieldV, and leaves the same
# generators.  The momenta are one view of the 4 directions, as linkField of
# a GpuGauge has them.

proc gpuFills(R: typedesc): int =
  ## gaussian and u1 of color vector fields and randomTAH of a gauge field
  ## from the generators on the GPU against the host fills: the fields that
  ## differ beyond rounding and the generators that differ
  var rv = lo.newRNGFieldV(R, seed)
  var g = newRngGpu(lo.newRNGFieldV(R, seed))
  var v, vg, w, wg = lo.ColorVector()
  var p = lo.newgauge
  var pg = lo.newgauge
  threads:
    v.gaussian rv
    p.randomTAH rv
    w.u1 rv
  let nb = sizeof(v[0])*lo.nSitesOuter  # bytes of a field
  let mb = sizeof(p[0][0])*lo.nSitesOuter
  let dv = gpuMalloc(nb)
  let dp = gpuMalloc(4*mb)
  var pv = gpuFieldView(lo, typeof(p[0][0]), dp)
  pv.d.n = 4*pv.d.n
  pv.d.ne = 0
  g.gaussian gpuFieldView(lo, typeof(v[0]), dv)
  gpuMemCpyToCpu(addr vg[0], dv, nb)
  g.randomTAH pv
  for mu in 0..3: gpuMemCpyToCpu(addr pg[mu][0], cast[pointer](cast[int](dp) + mu*mb), mb)
  g.u1 gpuFieldView(lo, typeof(v[0]), dv)
  gpuMemCpyToCpu(addr wg[0], dv, nb)
  var rd = lo.newRNGFieldV(R, 1)
  g.download rd
  var g0: R
  let eps = float(epsilon(typeof(gaussian(g0))))
  template differs(what: string) =
    echo $R, ": ", what, " differs"
    inc result
  if not near(vg, v, eps): differs "gaussian"
  if not near(wg, w, eps): differs "u1"
  for mu in 0..3:
    if not near(pg[mu], p[mu], eps): differs "randomTAH " & $mu
  if rd.s != rv.s: differs "the generators"
  gpuFree(dv)
  gpuFree(dp)
  g.free

proc laneFills(R: typedesc): int =
  ## gaussian of a field of SIMD sites of one lane against the host fill: 1
  ## if they differ beyond rounding.  The fill kernel of the CPU backend
  ## takes the lane of such a site, as `{}` of a Field does.
  var r1 = l1.newRNGField(R, seed)
  var g = newRngGpu(l1, l1.newRNGField(R, seed))
  var m, mg = l1.ColorMatrix(3)
  threads:
    m.gaussian r1
  let nb = sizeof(m[0])*l1.nSitesOuter
  let dm = gpuMalloc(nb)
  g.gaussian gpuFieldView(l1, typeof(m[0]), dm)
  gpuMemCpyToCpu(addr mg[0], dm, nb)
  var g0: R
  if not near(mg, m, float(epsilon(typeof(gaussian(g0))))): inc result
  gpuFree(dm)
  g.free

suite "RngGpu fills of field views":
  test "RngMilc6": check gpuFills(RngMilc6) == 0
  test "MRG32k3a": check gpuFills(MRG32k3a) == 0
  test "Philox4x64": check gpuFills(Philox4x64) == 0
  test "Threefry4x64": check gpuFills(Threefry4x64) == 0
  test "SIMD sites of one lane":
    when backendIsCpu:  # a device has every site as lanes
      check laneFills(RngMilc6) == 0
      check laneFills(MRG32k3a) == 0

qexFinalize()
