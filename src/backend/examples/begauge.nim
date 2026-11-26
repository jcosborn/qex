## The gauge kernels of gauge/gaugeGpu and the fills of rng/rngGpu (the
## library) against their array kernels as they were before they became
## field code (gaugeGpuArr, rngGpuArr), one device per rank.
##
## Parts, each with objects of its own, freed before the next part:
##   gauge  gauge action (actionA), plaqs, gauge force (forceA with the halo
##          current), norm2 of momenta, link update (expUpdate), halo
##          update (the exchange of the links)
##   rng    random momenta (randomTAH), gaussian color vectors (gaussian)
## A part prints its device memory: the objects of the array kernels,
## counted from their arrays, those of the library, about as much (their
## types do not show their sizes; today they hold the same arrays), and the
## arrays of the program.
##
## Check lines come first: the library against the array kernels, and both
## against actionA and forceA of gauge/gaugeAction; then the RNG fills, whose
## generators must also end in the same state (0 sites differ).  Each line
## ends in PASS or FAIL against its tolerance; the last line counts them,
## and a FAIL makes the exit status 1.
##
## Then the times [ms per call] (backend/examples/benchTurns): each row
## runs its two forms in turn for -warm seconds, then times -reps calls of
## the array kernels, of the library, of the array kernels and of the
## library, without host work in between (pass 1, pass 2), and prints the
## best and the mean of each.  The ratios library/array follow at the end.
## Quote the mean of pass 2: both forms in the sustained state of the
## device, every call counted, as in a trajectory and as the per kernel
## averages of a profiler.  A best well below its mean says that calls ran
## in different states of the device, or that the machine was shared (on a
## shared CPU node the best is the better number).
##   -lat:16,16,16,16  -reps:10  -warm:1 (seconds)  -part:gauge,rng
##   -ref:1 (0 skips the CPU references)
import qex, gauge, physics/qcdTypes
import backend/[accel, cgfield]
import gauge/gaugeGpu, rng/rngGpu  # the library
import gaugeGpuArr, rngGpuArr  # the array kernels
import benchTurns
import std/[strutils, strformat]

qexInit()
let lat = intSeqParam("lat", @[16,16,16,16])
var tu = Turns(reps: intParam("reps", 10), warm: floatParam("warm", 1.0))
let parts = strParam("part", "gauge,rng").split(',')
let cpuRef = intParam("ref", 1) != 0
let lo = lat.newLayout
const V = typeof(lo).V
let n = lo.nSites
let gc = GaugeActionCoeffs(plaq: 5.4, adjplaq: -1.35)
echo &"begauge: lattice {lat.join(\",\")}  ranks {nRanks}  threads {getMaxThreads()}  V {V}  reps {tu.reps}  warm {tu.warm} s"
for p in parts:
  if p notin ["gauge", "rng"]: qexError "begauge: no part ", p

proc bytes[V: static int](g: gaugeGpuArr.GpuGauge[V]): int =
  ## the links, the neighbor table and the order of g
  g.n*(4*18*sizeof(float) + 21*sizeof(int32))

proc gaugePart() =
  var rng = lo.newRNGField(RngMilc6, 987654321)
  var g = lo.newGauge
  var w = lo.newGauge
  var p = lo.newGauge  # momenta
  var z = lo.newGauge
  g.random rng
  w.random rng
  threads:
    g.projectSU
    for mu in 0..3:
      for e in p[mu]: p[mu][e].projectTAH(w[mu][e])
      z[mu] := 0
  var ga = gaugeGpuArr.newGpuGauge(lo)
  var gl = gaugeGpu.newGpuGauge(lo)
  ga.upload(ga.u, g)
  gl.upload(gl.u, g)
  let fa = ga.newLinks  # forces
  let fl = gl.newLinks
  let pa = ga.newLinks  # momenta
  let pl = gl.newLinks
  memory("gauge", ga.bytes, 4*4*18*n*sizeof(float))
  var ha = lo.newGauge
  var hl = lo.newGauge
  ga.upload(fa, z)
  gl.upload(fl, z)
  ga.forceA(gc, fa, -1.0)  # fa = F, with the exchange of the new links in the force, as in a trajectory
  gl.forceA(gc, fl, -1.0)
  ga.download(ha, fa)
  gl.download(hl, fl)
  tu.check("gauge force  library vs array  |a-b|^2/|b|^2", rel2(hl, ha), 1e-26)
  if cpuRef:
    var fc = lo.newGauge
    gc.forceA(g, fc)
    tu.check("gauge force  array vs CPU  |a-b|^2/|b|^2", rel2(ha, fc), 1e-26)
    tu.check("gauge force  library vs CPU  |a-b|^2/|b|^2", rel2(hl, fc), 1e-26)
  let aa = ga.actionA(gc)
  let al = gl.actionA(gc)
  tu.check("gauge action  library vs array  |a-b|/|b|", rel(al, aa), 1e-12)
  if cpuRef:
    let ac = gc.actionA(g)
    tu.check("gauge action  array vs CPU  |a-b|/|b|", rel(aa, ac), 1e-12)
    tu.check("gauge action  library vs CPU  |a-b|/|b|", rel(al, ac), 1e-12)
  let qa = ga.plaqs
  let ql = gl.plaqs
  tu.check("plaqs  library vs array  max |a-b|/|b|", max(rel(ql[0], qa[0]), rel(ql[1], qa[1])), 1e-12)
  ga.upload(pa, p)
  gl.upload(pl, p)
  tu.check("norm2  library vs array  |a-b|/|b|", rel(gl.norm2(pl), ga.norm2(pa)), 1e-12)
  ga.expUpdate(pa, 0.1)
  gl.expUpdate(pl, 0.1)
  ga.download(ha, ga.u)
  gl.download(hl, gl.u)
  tu.check("link update  library vs array  |a-b|^2/|b|^2", rel2(hl, ha), 1e-26)
  tu.timeHeader
  tu.pair("gauge action"):
    discard ga.actionA(gc)
  do:
    discard gl.actionA(gc)
  tu.pair("plaqs"):
    discard ga.plaqs
  do:
    discard gl.plaqs
  tu.pair("gauge force"):
    ga.forceA(gc, fa, 1e-9)
  do:
    gl.forceA(gc, fl, 1e-9)
  tu.pair("norm2"):
    discard ga.norm2(pa)
  do:
    discard gl.norm2(pl)
  tu.pair("link update"):
    ga.expUpdate(pa, 0.1)
  do:
    gl.expUpdate(pl, 0.1)
  tu.pair("halo update"):
    ga.fresh = false
    ga.update
  do:
    gl.fresh = false
    gl.update
  for d in [fa, fl, pa, pl]: gpuFree(d)
  ga.free
  gl.free

proc rngPart() =
  ## The library fills field views over the arrays of the array kernels'
  ## layout: the momenta as one field of all links (GpuGauge.linkField),
  ## the gaussians as a color vector field.
  var ra = lo.newRNGFieldV(RngMilc6, 4321)
  var rl = lo.newRNGFieldV(RngMilc6, 4321)
  var ga = rngGpuArr.newRngGpu(ra)
  var gl = rngGpu.newRngGpu(rl)
  let m = 4*18*n  # momenta, then 6 reals per site
  let pa = cast[ptr UncheckedArray[float]](gpuMalloc(m*sizeof(float)))
  let pl = cast[ptr UncheckedArray[float]](gpuMalloc(m*sizeof(float)))
  let xa = cast[ptr UncheckedArray[float]](gpuMalloc(6*n*sizeof(float)))
  let xl = cast[ptr UncheckedArray[float]](gpuMalloc(6*n*sizeof(float)))
  var pv = gpuFieldView(lo, DColorMatrixV, pl)
  pv.d.n = 4*pv.d.n
  pv.d.ne = 0
  let xv = gpuFieldView(lo, DColorVectorV, xl)
  let nw = rngWords(RngMilc6)
  memory("rng", nw*n*sizeof(uint32), 2*(m + 6*n)*sizeof(float))
  proc host(d: ptr UncheckedArray[float]; k: int): seq[float] =
    result = newSeq[float](k)
    gpuMemCpyToCpu(addr result[0], d, k*sizeof(float))
  proc differ(): float =
    ## sites of all ranks whose generators differ
    ga.download ra
    gl.download rl
    var c = 0.0
    for k in 0..<n:
      for j in 0..<nw:
        let i = (k div V)*(nw*V) + j*V + k mod V
        if ra.s[i] != rl.s[i]:
          c += 1
          break
    rankSum(c)
    c
  ga.randomTAH pa
  gl.randomTAH pv
  tu.check("random momenta  library vs array  |a-b|^2/|b|^2", rel2(host(pl, m), host(pa, m)), 1e-14)
  tu.check("random momenta  sites whose generators differ", differ(), 0)
  ga.gaussian(xa, 6)
  gl.gaussian xv
  tu.check("gaussian  library vs array  |a-b|^2/|b|^2", rel2(host(xl, 6*n), host(xa, 6*n)), 1e-14)
  tu.check("gaussian  sites whose generators differ", differ(), 0)
  tu.timeHeader
  tu.pair("random momenta"):
    ga.randomTAH pa
  do:
    gl.randomTAH pv
  tu.pair("gaussian"):
    ga.gaussian(xa, 6)
  do:
    gl.gaussian xv
  for d in [pa, pl, xa, xl]: gpuFree(d)
  ga.free
  gl.free

if "gauge" in parts: gaugePart()
if "rng" in parts: rngPart()
tu.finish
qexExit(if tu.fail > 0: 1 else: 0)
