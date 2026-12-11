## Staggered HMC as examples/staghmc, with the links, momenta and fermion
## fields resident on the GPU and every step of the trajectories in GPU
## kernels.  The momenta and the fermion source come from the generators
## of the same host random number field as in staghmc, run on the device
## (rng/rngGpu), so the two programs give the same trajectories.
##   -rg: ranks per dimension, with the lanes as in bestagcg
##   -hot:1 starts from random links instead of unit ones, as staghmc -hot:1
##   -mixed:1 solves in mixed precision, restarting single precision CGs
##   -recon:0 keeps 18 reals per link in the solvers, which otherwise take
##   stagReals (12 on a device, 14 with the CPU backend) and so need SU(3)
##   links (the random ones of -hot:1 are so to 1e-10)
##   -ipc:0 MPI for peers on the node too
##   -check:1 first compares the gauge action, gauge force, link update and
##   fermion force and random numbers with the CPU ones on a random gauge
##   field, and exits with 1 if one differs beyond rounding
import qex, gauge, physics/[qcdTypes, stagSolve, stagGpu], gauge/gaugeGpu
import backend/[accel, cgfield], rng/rngGpu, comms/halogpu
import mdevolve
import times, macros

qexinit()

let
  lat = intSeqParam("lat", @[8,8,8,8])
  rg = intSeqParam("rg")
  beta = floatParam("beta", 6.0)
  adjFac = floatParam("adjFac", -0.25)
  tau = floatParam("tau", 2.0)
  gsteps = intParam("gsteps", 32)
  fsteps = intParam("fsteps", 32)
  trajs = intParam("trajs", 10)
  seed = intParam("seed", int(1000*epochTime())).uint64
  mass = floatParam("mass", 0.1)
  arsq = floatParam("arsq", 1e-20)
  frsq = floatParam("frsq", 1e-12)

macro echoparam(x: typed): untyped =
  let n = x.repr
  result = quote do:
    echo `n`, ": ", `x`

echoparam(beta)
echoparam(adjFac)
echoparam(tau)
echoparam(gsteps)
echoparam(fsteps)
echoparam(trajs)
echoparam(seed)
echoparam(mass)
echoparam(arsq)
echoparam(frsq)

let
  gc = GaugeActionCoeffs(plaq: beta, adjplaq: beta*adjFac)
  lo = if rg.len > 0: newLayout(lat, VLEN, rg, innerGeom(lat, rg, static(VLEN))) else: lat.newLayout
  vol = lo.physVol

var r = lo.newRNGFieldV(RngMilc6, seed)  # in the layout of the fields, as on the GPU
var R: RngMilc6  # global RNG
R.seed(seed, 987654321)

var g = lo.newgauge
if intParam("hot", 0) != 0: g.random r  # random links instead of unit ones
else: g.unit
var psi = lo.ColorVector()
var gs = lo.newgauge  # unit links with the phases of the fermions
gs.unit
threads:
  gs.setBC
  threadBarrier()
  gs.stagPhase

haloIpc = intParam("ipc", 1) != 0
haloReals = intParam("hreals", 12)
haloEarly = intParam("hearly", 1) != 0
var gg = newGpuGauge(lo, su3 = true)
gg.echoHalo
let reals = if intParam("recon", 1) != 0: stagReals else: 18
var s = newStagGpu(gs, float64, reals)
var ss: StagGpu[VLEN,float32]  # single precision solver with -mixed:1
let ssp = if intParam("mixed", 0) != 0: (ss = newStagGpu(gs, float32, reals); addr ss) else: nil
echo "GPU links: ", s.nl, " reals", (if s.lb == nil: ", forward only" else: ""), "  peer IPC: ", haloIpc
let sg = stagSigns(gs)
let mom = gg.newLinks  # momenta
let g0 = gg.newLinks  # links at the start of the trajectory
let phi = cast[ptr UncheckedArray[float]](gpuMalloc(6*s.n*sizeof(float)))
let x = cast[ptr UncheckedArray[float]](gpuMalloc(6*s.n*sizeof(float)))
let momv = gg.linkField(mom)  # field views of the RNG fills
let xv = gpuFieldView(lo, DColorVectorV, x)

var spa = initSolverParams()
spa.r2req = arsq
spa.maxits = 10000
spa.verbosity = 0
var spf = initSolverParams()
spf.r2req = frsq
spf.maxits = 10000
spf.verbosity = 0

proc olf(f: var auto, v1: auto, v2: auto) =
  var t {.noInit.}: type(f)
  for i in 0..<v1.len:
    for j in 0..<v2.len:
      t[i,j] := v1[i] * v2[j].adj
  projectTAH(f, t)

proc oneLinkForce(f: auto, p: auto, g: auto) =
  let t = newTransporters(g, p, 1)
  for mu in 0..<g.len:
    discard t[mu] ^* p
  for mu in 0..<g.len:
    for i in f[mu]:
      olf(f[mu][i], p[i], t[mu].field[i])
    for i in f[mu].odd:
      f[mu][i] *= -1

proc rel(a, b: auto): float =
  ## |a-b|^2/|b|^2 summed over the fields
  var d, n = 0.0
  threads:
    var dt, nt = 0.0
    for mu in 0..<a.len:
      dt += norm2(a[mu] - b[mu])
      nt += b[mu].norm2
    threadMaster:
      d = dt
      n = nt
  d/n

if intParam("check", 0) != 0:
  var bad = 0  # comparisons beyond rounding: action 1e-12 relative, others 1e-20 squared
  template ok(name: string; c: bool) =
    if not c:
      echo "check ", name, " FAILED"
      inc bad
  var rc = lo.newRNGField(RngMilc6, seed + 1)
  var gr = lo.newgauge
  var f = lo.newgauge
  var fg = lo.newgauge
  var z = lo.newgauge
  gr.random rc
  threads:
    gr.projectSU  # SU(3) to rounding, as the solvers with links of 12 reals need
    for mu in 0..<z.len: z[mu] := 0
  gg.upload(gg.u, gr)
  let (ac, ag) = (gc.actionA(gr), gg.actionA(gc))
  echo "check actionA  CPU: ", ac, "  GPU: ", ag
  ok("actionA", abs(ag - ac) <= 1e-12*abs(ac))
  gc.forceA(gr, f)
  gg.upload(mom, z)
  gg.forceA(gc, mom, -1.0)
  gg.download(fg, mom)
  echo "check forceA  |GPU-CPU|^2/|CPU|^2: ", rel(fg, f)
  ok("forceA", rel(fg, f) < 1e-20)
  var rgc = newRngGpu(lo, rc)
  var pr = lo.newgauge
  threads: pr.randomTAH rc
  threads: axexpmuly(f, 0.3, pr, gr)
  gg.upload(mom, pr)
  gg.expUpdate(mom, 0.3)
  gg.download(fg, gg.u)
  echo "check exp  |GPU-CPU|^2/|CPU|^2: ", rel(fg, f)
  ok("exp", rel(fg, f) < 1e-20)
  gg.upload(gg.u, gr)
  threads:
    gr.setBC
    threadBarrier()
    gr.stagPhase
    psi.gaussian rc
  rgc.randomTAH momv
  rgc.gaussian xv
  gg.download(fg, mom)
  var xr = lo.ColorVector()
  gpuMemCpyToCpu(addr xr[0], x, 6*s.n*sizeof(float))
  var rd = lo.newRNGField(RngMilc6, seed + 2)
  rgc.download rd
  var nd = 0.0  # generators differing from the host ones
  for j in rd.l.sites:
    if rd[j] != rc[j]: nd += 1
  getDefaultComm().allReduce(nd)
  echo "check random  |GPU-CPU|^2/|CPU|^2: ", rel(fg, pr), " ", rel([xr], [psi]), "  generators differing: ", nd
  ok("random", rel(fg, pr) < 1e-20 and rel([xr], [psi]) < 1e-20 and nd == 0)
  let stag = newStag(gr)
  var ph = lo.ColorVector()
  var ps = lo.ColorVector()
  threads:
    stag.D(ph, psi, mass)
    threadBarrier()
    ph.odd := 0
  var sp = initSolverParams()
  sp.r2req = 1e-24
  sp.maxits = 10000
  sp.verbosity = 0
  stag.solve(ps, ph, mass, sp)
  f.oneLinkForce(ps, gr)
  s.setLinks(gg, sg)
  gpuMemCpyToGpu(x, addr psi[0], 6*s.n*sizeof(float))
  s.applyM(phi, x, mass)
  s.solveM(x, phi, mass, sp)
  gg.upload(mom, z)
  s.forceM(gg, sg, mom, x, -1.0)
  gg.download(fg, mom)
  var xg = lo.ColorVector()
  gpuMemCpyToCpu(addr xg[0], x, 6*s.n*sizeof(float))
  var dx, nx = 0.0
  threads:
    let a = norm2(xg - ps)
    let b = ps.norm2
    threadMaster:
      dx = a
      nx = b
  echo "check solve  |GPU-CPU|^2/|CPU|^2: ", dx/nx
  echo "check fermion force  |GPU-CPU|^2/|CPU|^2: ", rel(fg, f)
  ok("solve", dx/nx < 1e-20)
  ok("fermion force", rel(fg, f) < 1e-20)
  if bad > 0: qexExit(1)

gg.upload(gg.u, g)
echo "plaq: ", gg.plaq
echo "actionA: ", gg.actionA(gc)

proc mdt(t: float) =
  tic()
  gg.expUpdate(mom, t)
  toc("mdt")

proc mdv(t: float) =
  tic()
  gg.forceA(gc, mom, t)
  toc("mdv")

proc setLinks() =
  s.setLinks(gg, sg)
  if ssp != nil: ssp[].setLinks(gg, sg)

proc mdvf(t: float) =
  tic()
  setLinks()
  toc("fforce links")
  s.solveM(x, phi, mass, spf, ssp)
  toc("fforce solve")
  s.forceM(gg, sg, mom, x, -0.5*t/mass)
  toc("mdvf")

proc mdvAll(t: openarray[float]) =
  if t[0] != 0: mdv t[0]
  if t[1] != 0: mdvf t[1]

let
  (VAll,T) = newIntegratorPair(mdvAll, mdt)
  H = newParallelEvolution(
    mkOmelyan2MN(steps = gsteps, V = VAll[0], T = T),
    mkOmelyan2MN(steps = fsteps, V = VAll[1], T = T))

let rgpu = newRngGpu(r)
for n in 1..trajs:
  tic()
  let t0 = epochTime()
  rgpu.randomTAH momv
  rgpu.gaussian xv
  toc("random")
  gg.copy(g0, gg.u)
  setLinks()
  s.applyM(phi, x, mass)
  toc("init traj")
  s.solveM(x, phi, mass, spa, ssp)
  toc("fa solve 1")
  let
    p2 = gg.norm2(mom)
    ga0 = gg.actionA(gc)
    fa0 = 0.5*s.norm2(x)
    k0 = 0.5*p2 - (16*vol).float
    h0 = ga0 + fa0 + k0
  toc("init gauge action")
  echo "Begin H: ",h0,"  Sg: ",ga0,"  Sf: ",fa0,"  T: ",k0

  H.evolve tau
  H.finish
  toc("evolve")

  let p2e = gg.norm2(mom)
  setLinks()
  s.solveM(x, phi, mass, spa, ssp)
  toc("fa solve 2")
  let
    ga1 = gg.actionA(gc)
    fa1 = 0.5*s.norm2(x)
    k1 = 0.5*p2e - (16*vol).float
    h1 = ga1 + fa1 + k1
  toc("final gauge action")
  echo "End H: ",h1,"  Sg: ",ga1,"  Sf: ",fa1,"  T: ",k1

  let
    dH = h1 - h0
    acc = exp(-dH)
    accr = R.uniform
  if accr <= acc:  # accept
    echo "ACCEPT:  dH: ",dH,"  exp(-dH): ",acc,"  r: ",accr
  else:  # reject
    echo "REJECT:  dH: ",dH,"  exp(-dH): ",acc,"  r: ",accr
    gg.copy(gg.u, g0)
    gg.fresh = false
  echo "plaq: ", gg.plaq, "  traj secs: ", epochTime() - t0

echoTimers()
qexfinalize()
