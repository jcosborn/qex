## HYP smearing of gauge/hypGpu (the library) against its array kernels as
## they were before they became field code (hypGpuArr on gaugeGpuArr), one
## device per rank, with the coefficients of staghmcgpu_sh.
##
## Parts, each with objects of its own, freed before the next part:
##   smear   HYP smear (smear); before each call the links count as changed,
##           as after a link update, so both forms exchange the thin links
##   force   HYP force (force) of a random chain, signs 1, every site as even,
##           on the levels of one smear
##   reunit  projection of the links to SU(3) (reunit)
## A part prints its device memory: the objects of the array kernels,
## counted from their arrays, those of the library, about as much (their
## types do not show their sizes; today they hold the same arrays), and the
## arrays of the program.  At 32^4 on one device the force part takes 30 GB.
##
## Check lines come first: the library against the array kernels, and both
## against smear and force of gauge/hypsmear2 (with contractProjectTAH),
## each ending in PASS or FAIL against its tolerance; the last line counts
## them, and a FAIL makes the exit status 1.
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
##   -lat:16,16,16,16  -reps:10  -warm:1 (seconds)  -part:smear,force,reunit
##   -ref:1 (0 skips the CPU references)
import qex, gauge, physics/qcdTypes
import gauge/[hypsmear, hypsmear2]
import backend/accel
import gauge/[gaugeGpu, hypGpu]  # the library
import gaugeGpuArr, hypGpuArr  # the array kernels
import benchTurns
import std/[strutils, strformat]

qexInit()
let lat = intSeqParam("lat", @[16,16,16,16])
var tu = Turns(reps: intParam("reps", 10), warm: floatParam("warm", 1.0))
let parts = strParam("part", "smear,force,reunit").split(',')
let cpuRef = intParam("ref", 1) != 0
let lo = lat.newLayout
const V = typeof(lo).V
let n = lo.nSites
let coef = HypCoefs(alpha1: 0.4, alpha2: 0.5, alpha3: 0.5)
echo &"behyp: lattice {lat.join(\",\")}  ranks {nRanks}  threads {getMaxThreads()}  V {V}  reps {tu.reps}  warm {tu.warm} s"
for p in parts:
  if p notin ["smear", "force", "reunit"]: qexError "behyp: no part ", p

proc bytes[V: static int](g: gaugeGpuArr.GpuGauge[V]): int =
  ## the links, the neighbor table and the order of g
  g.n*(4*18*sizeof(float) + 21*sizeof(int32))

proc bytes[V: static int](h: hypGpuArr.HypGpu[V]): int =
  ## the levels, the derivatives, the neighbor table and the order of h
  sizeof(float)*18*(80*h.nb + 4*h.n) + sizeof(int32)*(8*h.nb + (h.n + h.nr + 15) div 16)

proc hostLinks(): auto =
  ## random SU(3) links
  var rng = lo.newRNGField(RngMilc6, 987654321)
  var g = lo.newGauge
  g.random rng
  threads: g.projectSU
  g

proc smearPart() =
  let g = hostLinks()
  var ga = gaugeGpuArr.newGpuGauge(lo)
  var gl = gaugeGpu.newGpuGauge(lo)
  ga.upload(ga.u, g)
  gl.upload(gl.u, g)
  var ha = hypGpuArr.newHypGpu(lo)
  var hl = hypGpu.newHypGpu(lo)
  let fa = ga.newLinks  # smeared links
  let fl = gl.newLinks
  memory("smear", ga.bytes + ha.bytes, 2*4*18*n*sizeof(float))
  ha.smear(coef, ga, fa)
  hl.smear(coef, gl, fl)
  var sa = lo.newGauge
  var sl = lo.newGauge
  ga.download(sa, fa)
  gl.download(sl, fl)
  tu.check("HYP smear  library vs array  |a-b|^2/|b|^2", rel2(sl, sa), 1e-26)
  if cpuRef:
    var sc = lo.newGauge
    newHypTemps(g).smear(coef, sc)
    tu.check("HYP smear  array vs CPU  |a-b|^2/|b|^2", rel2(sa, sc), 1e-26)
    tu.check("HYP smear  library vs CPU  |a-b|^2/|b|^2", rel2(sl, sc), 1e-26)
  tu.timeHeader
  tu.pair("HYP smear"):
    ga.fresh = false
    ha.smear(coef, ga, fa)
  do:
    gl.fresh = false
    hl.smear(coef, gl, fl)
  for d in [fa, fl]: gpuFree(d)
  ha.free
  hl.free
  ga.free
  gl.free

proc forcePart() =
  let g = hostLinks()
  var rng = lo.newRNGField(RngMilc6, 12345)
  var ch = lo.newGauge  # the chain
  var z = lo.newGauge
  ch.gaussian rng
  threads:
    for mu in 0..3: z[mu] := 0
  var ga = gaugeGpuArr.newGpuGauge(lo)
  var gl = gaugeGpu.newGpuGauge(lo)
  ga.upload(ga.u, g)
  gl.upload(gl.u, g)
  var ha = hypGpuArr.newHypGpu(lo)
  var hl = hypGpu.newHypGpu(lo)
  let fa = ga.newLinks  # smeared links
  let fl = gl.newLinks
  let c = ga.newLinks  # the chain, read by both forms
  let pa = ga.newLinks  # p += TAH(F U^+)
  let pl = gl.newLinks
  let sg = cast[ptr UncheckedArray[float]](gpuMalloc(8*n*sizeof(float)))
  var ones = newSeq[float](8*n)
  for x in ones.mitems: x = 1.0
  gpuMemCpyToGpu(sg, addr ones[0], 8*n*sizeof(float))
  ga.upload(c, ch)
  ga.upload(pa, z)
  gl.upload(pl, z)
  memory("force", ga.bytes + ha.bytes, (5*4*18 + 8)*n*sizeof(float))
  ha.smear(coef, ga, fa)
  hl.smear(coef, gl, fl)
  ha.force(coef, ga, fa, c, sg, n, pa)
  hl.force(coef, gl, fl, c, sg, n, pl)
  var qa = lo.newGauge
  var ql = lo.newGauge
  ga.download(qa, pa)
  gl.download(ql, pl)
  tu.check("HYP force  library vs array  |a-b|^2/|b|^2", rel2(ql, qa), 1e-24)
  if cpuRef:
    var sc = lo.newGauge
    var f = lo.newGauge
    let ht = newHypTemps(g)
    ht.smear(coef, sc)
    ht.force(coef, f, ch)
    threads: contractProjectTAH(f, f, g)
    tu.check("HYP force  array vs CPU  |a-b|^2/|b|^2", rel2(qa, f), 1e-24)
    tu.check("HYP force  library vs CPU  |a-b|^2/|b|^2", rel2(ql, f), 1e-24)
  tu.timeHeader
  tu.pair("HYP force"):
    ha.force(coef, ga, fa, c, sg, n, pa)
  do:
    hl.force(coef, gl, fl, c, sg, n, pl)
  for d in [fa, fl, c, pa, pl, sg]: gpuFree(d)
  ha.free
  hl.free
  ga.free
  gl.free

proc reunitPart() =
  ## links 0.01 off SU(3)
  var g = hostLinks()
  var rng = lo.newRNGField(RngMilc6, 54321)
  var d = lo.newGauge
  d.gaussian rng
  threads:
    for mu in 0..3: g[mu] += 0.01*d[mu]
  var ga = gaugeGpuArr.newGpuGauge(lo)
  var gl = gaugeGpu.newGpuGauge(lo)
  ga.upload(ga.u, g)
  gl.upload(gl.u, g)
  memory("reunit", ga.bytes, 0)
  let sa = ga.reunit
  let sl = gl.reunit
  echo "reunit  deviation from SU(3) before and after, (average, maximum): array ", sa, "  library ", sl
  var ua = lo.newGauge
  var ul = lo.newGauge
  ga.download(ua, ga.u)
  gl.download(ul, gl.u)
  tu.check("reunit  library vs array  |a-b|^2/|b|^2", rel2(ul, ua), 1e-26)
  tu.timeHeader
  tu.pair("reunit"):
    discard ga.reunit
  do:
    discard gl.reunit
  ga.free
  gl.free

if "smear" in parts: smearPart()
if "force" in parts: forcePart()
if "reunit" in parts: reunitPart()
tu.finish
qexExit(if tu.fail > 0: 1 else: 0)
