import qex, gauge/[hypsmear, hypsmear2], comms/halo
import std/importutils
import testutils

qexInit()
letParam:
  lat = latticeFromLocalLattice(@[4,4,4,4], nRanks)
let coef = HypCoefs(alpha1: 0.4, alpha2: 0.5, alpha3: 0.5)

proc finiteBits(bits: uint64): bool =
  (bits and 0x7ff0000000000000'u64) != 0x7ff0000000000000'u64

proc compare(x, y: auto, tolerance: float) =
  let lo = x[0].l
  let delta = newOneOf x[0]
  var invalid = 0
  for mu in 0..<x.len:
    # Check stored components before arithmetic: fast-math can assume a
    # floating-point function's argument/result is finite and erase its guard.
    for e in 0..<lo.nSitesOuter:
      for i in 0..<x[mu][0].nrows:
        for j in 0..<x[mu][0].ncols:
          for k in 0..<lo.V:
            if not finiteBits(cast[uint64](x[mu][e][i,j].re[k])): inc invalid
            if not finiteBits(cast[uint64](x[mu][e][i,j].im[k])): inc invalid
    threads:
      delta := x[mu] - y[mu]
    let error = delta.norm2 / max(1.0, y[mu].norm2)
    check error < tolerance
  rankSum(invalid)
  check invalid == 0

proc smearAndForce(g: auto) =
  ## The smear and the force of hypsmear2 on gaussian g against hypsmear,
  ## twice, with the halo intermediates poisoned.
  let
    lo = g[0].l
    chain = newOneOf g
    reference = newOneOf g
    candidate = newOneOf g
    fReference = newOneOf g
    fCandidate = newOneOf g
  var rng = lo.newRNGField(MRG32k3a, 987654321'u)
  var info: PerfInfo
  threads:
    g.gaussian rng
    chain.gaussian rng
  let pullback = coef.smearGetForce(g, reference, info)
  pullback(fReference, chain)
  let ht = newHypTemps(g)
  privateAccess(ht.type)
  let undefined = cast[float](0x7ff8000000000001'u64)
  for repeat in 0..1:
    # Forward only constructs a subset of these padded intermediates.
    # Poisoning the rest pins the reverse pass's dependency domain.
    for mu in 0..<4:
      for nu in 0..<4:
        if mu == nu: continue
        ht.h1x[mu][nu].halo := undefined
        ht.h1[mu][nu].halo := undefined
        ht.h2x[mu][nu].halo := undefined
        ht.h2[mu][nu].halo := undefined
    ht.smear(coef, candidate)
    ht.force(coef, fCandidate, chain)
    compare(candidate, reference, 1e-18)
    compare(fCandidate, fReference, 1e-16)

suite "HYP halo derivative domain":
  test "undefined halo intermediates never contribute to physical forces":
    subtest smearAndForce(lat.newLayout.newGauge)

  test "local extents 1 and 3 in directions without lanes":
    # Lanes 2,2,1,1 (V = 4). z and t have local extent o wherever the rank
    # count along them is even and 2 o elsewhere, which keeps the lattice
    # even. From 2 ranks on, o = 1 gives a direction with one site per rank,
    # where the halo sites beside the local sites are 0 steps away along it,
    # and o = 3 gives ranks with an origin of odd parity.
    let rg = latticeFromLocalLattice(@[1,1,1,1], nRanks)  # ranks per direction
    for o in [1, 3]:
      var lat = @[4*rg[0], 4*rg[1], 0, 0]
      for d in 2..3: lat[d] = (if rg[d] mod 2 == 0: o else: 2*o)*rg[d]
      subtest smearAndForce(newLayout(lat, 4, rg, @[2,2,1,1]).newGauge(3))

qexFinalize()
