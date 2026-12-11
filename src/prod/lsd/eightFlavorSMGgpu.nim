## Production script enabling HMC for eight flavor symmetric mass generation
## project by the Lattice Strong Dynamics collaboration.
##
## GPU version of eightFlavorSMG.nim: the same inputs, outputs and files, with
## the molecular dynamics on the GPU (hmc/hmcActionGpu).  -reals:14 keeps rows
## 0 and 1 and the determinant of the smeared links in the solvers;
## -force_stats:2 pulls each fermion force back through the smearing on its
## own at every step, as the host code, for the force stats of every step
## (1: of the first fermion force of each level and the first gauge force of
## each trajectory); -mixed:1 solves the
## fermion forces in mixed precision; -fixed_sums:0 takes the exact sums of
## the CG dot products (SumX) in the place of the fixed order ones; runs
## repeat bit for bit with either; -ipc:0 uses MPI for peers on the node too;
## -hreals:18 exchanges whole thin links where 12 exchange rows 0 and 1;
## -hearly:0 starts the halo messages of the links after the stores into
## peers.
##
## Designed to be backwards-compatible with stag_pv_hmc code under staghmc-devel
## branch of QEX. Hence, some of the code is reflective of conventions that I
## would not normally use these days (such as the inputs not using camel case
## and some of the strange choices for the formatting of the input XML file).
##
## If you're using this as an example for your own project, please make better
## choices for your own naming conventions -- don't take them from here.
##
## Author: Curtis Taylor Peterson <curtistaylorpetersonwork@gmail.com>

import std/[os]
import std/[strutils]
import std/[sequtils]

import qex

setGlobal("StaggeredSmearing", "HYP") # set HYP smearing
setGlobal("FUELCompat", "1") # enable FUEL compatibility (RNG)

import physics/[stagD]
import physics/[stagSolve]
import hmc/[hmcActionGpu]
import gauge/[gaugeGpu]
import comms/[halogpu]

qexInit(verb = 2)

echo "rank ", myRank, "/", nRanks
threads: echo "thread ", threadNum, "/", numThreads

#[ baseline setup ]#

proc parseGeometry(s: string): seq[int] =
  ## dot separated as eightFlavorSMG takes it, or comma separated
  if s.len == 0: @[] else: s.split({'.', ','}).mapIt(parseInt(it))

# read command line inputs
letParam:
  start_config = 0 # starting configuration
  end_config   = 1 # ending configuration
  config_space = 1 # number of trajectories (units) between configurations
  save_freq    = 0 # frequency of saving configurations (in configuration units)

  path = "./"          # global path to IO directory
  filename = "ckpoint" # base filename for checkpointing
  xml = currentSourcePath.parentDir() & "/eightFlavorSMG.xml" # path to input XML
  verbosity = 0 # verbosity of information printed by HMC engine

  rank_geom:
    parseGeometry = "" # if empty, guesses layout
  simd_geom:
    parseGeometry = "" # if empty, guesses layout
  reals = 18 # reals per link of the GPU solvers, 18 or 14
  force_stats = 1 # force stats: 1 of the first fermion and gauge forces of a trajectory, 2 of all
  timers = 0 # 1 prints the profile timers at the end
  mixed = 0 # 1 solves the fermion forces in mixed precision (forces change within f_tol)
  r2in = 1e-6 # inner FP32 CG squared tolerance, floored at FP32 epsilon
  recon64 = 0 # 1 reconstructs FP32 links with FP64 intermediates
  reconFma = 0 # 1 uses explicit FP32 fused reconstruction
  fixed_sums = 1 # 1 adds the CG dot products in a fixed order, 0 exactly; runs repeat bit for bit with either
  ipc = 1 # 1 peers on the same node store into each other's device memory, 0 MPI for them too
  hreals = 12 # reals per thin link in the halo exchange: 12 (rows 0 and 1, row 2 rebuilt) or 18
  hearly = 1 # 1 the halo messages of the links start before the stores into peers, 0 after

# read xml inputs - again, if you're using this as a reference, please, please, please
# note that many of the choices made here are legacy and may not reflect best practices
letXml xml:
  hmc:
    tau = 1.0    # trajectory length
    f_steps = 10 # number of fermion (outer) fermion/PV integrator steps
    g_steps = 3  # number of gauge (inner) integrator steps *PER* outer gauge update
    ferm_int_alg =  "2MN" # integrator for fermion/PV level
    gauge_int_alg = "2MN" # integrator for gauge level
    no_metropolis_until = 0 # accept unconditionally for configuration indices below this

  config_opts:
    start = "cold" # starting configuration: cold, hot, or read

  rng:
    parallel_seed = 987654321 # seed for the parallel RNG
    serial_seed   = 987654321 # seed for the serial (Metropolis) RNG

  action:
    geom:
      Ns = 8  # spatial extent
      Nt = 16 # temporal extent
      bc = "aaaa" # boundary conditions (a = antiperiodic, p = periodic)

    gauge:
      beta = 6.0 # bare gauge coupling

    ferm:
      Nf = 2      # number of staggered species (e.g., Nf = 1 for 4 Dirac fermions)
      mass = 0.05 # bare staggered fermion mass
      Nh = 1       # number of Hasenbusch per staggered species
      mass_h = 0.3 # bare Hasenbusch mass

    pv:
      num_pv = 8     # overall number of staggered Pauli-Villars species
      mass_pv = 0.75 # bare staggered Pauli-Villars mass

  smearing:
    nhyp_smearing: # nHYP smearing parameters
      alpha_1 = 0.4
      alpha_2 = 0.5
      alpha_3 = 0.5

  solver:
    a_tol = 1e-24    # action solver tolerance
    a_maxits = 10000 # action solver max iterations
    f_tol = 1e-16    # force solver tolerance
    f_maxits = 10000 # force solver max iterations

  basic_meas:
    plaq:
      plaq_freq = 1 # every N trajectories within each configuration block; counter resets per block

    ploop_freq = 1  # every N trajectories within each configuration block
    s4_freq = 1     # every N trajectories within each configuration block

    hmc_checks:
      rev_check_freq = 0 # frequency of reversibility checks (trajectory units)

installStandardParams()
processHelpParam()

echoParams()
echoXml()

if Nh != 0 and Nh != 1: qexError "eight flavor project only uses one Hasenbusch field"

# Convert XML boundary conditions to per-direction periodic flags
if bc.len != 4 or bc.anyIt(it notin {'p', 'a'}):
  qexFatal "Boundary conditions must contain exactly four characters, each 'p' ",
    "or 'a': ", bc
let periodic = bc.mapIt(it == 'p')

# set lattice up
let lattice = @[Ns, Ns, Ns, Nt]
let lo = case rank_geom.len:
  of 0:
    case simd_geom.len:
      of 0: lattice.newLayout()
      else:
        let comm = getDefaultComm()
        comm.newLayoutX(lattice, VLEN, @[], simd_geom)
  else:
    case simd_geom.len:
      of 0: lattice.newLayout(rank_geom)
      else: lattice.newLayout(VLEN, rank_geom, simd_geom)

# set RNG up
type RngType = RngMilc6
var r = lo.newRNGField(RngType, parallel_seed.uint64)
var s: RngType
s.seed(serial_seed, 987654321)

# set gauge field up
var
  g = lo.newGauge()
  uc = newGaugeConfiguration(g, alpha1 = alpha_1, alpha2 = alpha_2, alpha3 = alpha_3)

# set up solver parameters
var spa = initSolverParams()
spa.r2req = a_tol
spa.maxits = a_maxits
var spf = initSolverParams()
spf.r2req = f_tol
spf.maxits = f_maxits

#[ build action/integrator from inputs ]#

haloIpc = ipc != 0
haloReals = hreals
haloEarly = hearly != 0
var hmc = uc.newHmcGpu(s, r, tau, revCheckFreq = rev_check_freq, bc = periodic, reals = reals,
                       forceStats = force_stats, mixed = mixed != 0, fixed = fixed_sums != 0, r2in = r2in,
                       recon64 = recon64 != 0, reconFma = reconFma != 0)
hmc.gg.echoHalo

var fermionLevel = newGpuLevel(multiplier = f_steps, integrator = ferm_int_alg)

for _ in 0..<Nf:
  if Nh == 0: fermionLevel.add hmc.newStaggeredFermionAction(mass, spa, spf)
  else:
    fermionLevel.add hmc.newStaggeredFermionAction(mass_h, spa, spf)
    fermionLevel.add hmc.newStaggeredRatioAction(mass, mass_h, spa, spf)

for _ in 0..<num_pv:
  fermionLevel.add hmc.newStaggeredPauliVillarsAction(mass_pv, spa, spf)

hmc.add fermionLevel # outermost level

var gc = GaugeActionCoeffs(plaq: beta, adjplaq: -0.25*beta)
var ga = hmc.newGaugeAction(gc)
var gaugeLevel = newGpuLevel(multiplier = g_steps, integrator = gauge_int_alg)

gaugeLevel.add ga
hmc.add gaugeLevel # innermost level

#[ do HMC ]#

echo "== Action ===================="
echo hmc.description
echo "=============================="

# initialize gauge configuration
if start == "cold": hmc.cold()
elif start == "hot": hmc.hot()
elif start == "read":
  hmc.read(
    readParallelRNG = true,
    readSerialRNG = true,
    gaugeFilename = path & "/" & filename & "_" & $(start_config) & ".lat",
    parallelRNGFilename = path & "/" & filename & "_" & $(start_config) & ".parallelRNG",
    serialRNGFilename = path & "/" & filename & "_" & $(start_config) & ".serialRNG"
  )
else: qexError "invalid start type"

# run HMC trajectories
hmc.init(verbosity = verbosity)
for config in start_config..<end_config:
  for traj in 0..<config_space:
    aggregateTimers()  # merges the timer records of the earlier trajectories
    # run HMC
    hmc.run(forceAccept = config < no_metropolis_until)

    echo "== measurements =========="
    # Legacy schedule: restart the measurement counter for each configuration.
    # A frequency greater than config_space produces no measurements.
    if (plaq_freq > 0) and ((traj + 1) mod plaq_freq == 0): hmc.measurePlaquette()
    if (s4_freq > 0) and ((traj + 1) mod s4_freq == 0): hmc.measurePlaquetteS4()
    if (ploop_freq > 0) and ((traj + 1) mod ploop_freq == 0): hmc.measurePolyakovLoop()
    echo "=========================="

    # Because Anna will most certainly ask about it at some point, if you want to
    # make a measurement of some observable at this stage of the HMC, just copy-and-
    # paste the procedure for it in this code and call it at this location. You can
    # access the gauge field of the HMC object with hmc.getGauge(). That is, you
    # don't need to add a procedure to hmcAction --- you can just measure it here.
    # So if Anna asks, "can it measure psi-bar-psi?", you can say "yes, I just need
    # to copy it into the HMC driver code" ;)

  # save configuration
  if (save_freq > 0) and ((config + 1) mod save_freq == 0):
    hmc.write(
      writeParallelRNG = true,
      writeSerialRNG = true,
      gaugeFilename = path & "/" & filename & "_" & $(config + 1) & ".lat",
      parallelRNGFilename = path & "/" & filename & "_" & $(config + 1) & ".parallelRNG",
      serialRNGFilename = path & "/" & filename & "_" & $(config + 1) & ".serialRNG"
    )

if timers != 0: echoTimers()
qexFinalize()
