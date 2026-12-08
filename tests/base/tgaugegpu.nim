import testutils
import qex, gauge, physics/qcdTypes
import gauge/gaugeGpu
import backend/accel

# gauge/gaugeGpu: the action and force of plaq + adjplaq agree with actionA
# and forceA, the plaquettes and Polyakov loops with plaq and wline of the
# host links, and the coefficients they leave out, rect and pgm, raise
# ValueError as there, before the force changes its momenta.  Each with the
# halo exchange of 18 and of 12 reals per link, and with the messages started
# after and before the stores into peers.  Links off SU(3) go by 18 reals.

qexInit()
let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout
var g = lo.newGauge
var r = lo.newRNGField(RngMilc6, 987654321)
g.random r
threads: g.projectSU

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

for (nr, early) in [(18, false), (18, true), (12, true)]:
  haloReals = nr
  haloEarly = early
  var gg = newGpuGauge(lo, su3 = true)
  gg.upload(gg.u, g)
  let p = gg.newLinks

  suite "GPU gauge action, halo of " & $nr & " reals, early messages " & $early:
    let gc = GaugeActionCoeffs(plaq: 5.4, adjplaq: -1.35)

    test "actionA":
      check gg.nr == (if nr == 12 and siteLanes(VLEN) == 1: 12 else: 18)
      let a = gc.actionA(g)
      let b = gg.actionA(gc)
      check abs(b - a) <= 1e-12*abs(a)

    test "forceA":
      var f = lo.newGauge
      var z = lo.newGauge
      var fg = lo.newGauge
      var g2 = lo.newGauge
      g2.random r
      threads:
        g2.projectSU
        for mu in 0..<z.len: z[mu] := 0
      gc.forceA(g2, f)
      gg.upload(p, z)
      gg.upload(gg.u, g2)  # new links, as after a link update: the force exchanges their halo
      gg.forceA(gc, p, -1.0)  # p = F
      gg.download(fg, p)
      check rel(fg, f) <= 1e-26
      gg.upload(gg.u, g)

    test "plaqs and ploop":
      # plaqs: the planes with mu < 3 and with mu = 3, as MEASplaq of
      # staghmc_sh; ploop: the Polyakov loop of each direction, as wline
      let pl = g.plaq
      let ps = 2.0*(pl[0] + pl[1] + pl[2])
      let pt = 2.0*(pl[3] + pl[4] + pl[5])
      let q = gg.plaqs
      check abs(q[0] - ps) <= 1e-12*abs(ps)
      check abs(q[1] - pt) <= 1e-12*abs(pt)
      var w = newGpuGauge(lo)
      let t = gg.newLinks
      let wl = gg.ploop(w, t)
      let pg = lo.physGeom
      for mu in 0..3:
        var line = newSeq[int](pg[mu])
        for k in 0..<pg[mu]: line[k] = mu + 1
        let c = g.wline line
        check abs(wl[mu].re - c.re) <= 1e-12
        check abs(wl[mu].im - c.im) <= 1e-12
      gpuFree(t)
      w.free

    test "rect and pgm raise ValueError":
      var q = lo.newGauge
      var qg = lo.newGauge
      q.gaussian r
      for c in [GaugeActionCoeffs(plaq: 5.4, rect: -0.3), GaugeActionCoeffs(plaq: 5.4, pgm: 0.1),
                GaugeActionCoeffs(rect: -0.3), GaugeActionCoeffs(plaq: 5.4, rect: -0.3, pgm: 0.1, adjplaq: -1.35)]:
        expect ValueError: discard c.actionA(g)
        expect ValueError: discard gg.actionA(c)
        gg.upload(p, q)
        expect ValueError: gg.forceA(c, p, 1.0)
        gg.download(qg, p)
        check rel(qg, q) == 0.0

    test "links off SU(3) go by 18 reals":
      var q = lo.newGauge
      q.gaussian r
      gg.upload(gg.u, q)
      check gg.nr == 18
      let a = gc.actionA(q)
      let b = gg.actionA(gc)
      check abs(b - a) <= 1e-12*abs(a)
      gg.upload(gg.u, g)
      check gg.nr == (if nr == 12 and siteLanes(VLEN) == 1: 12 else: 18)

  gpuFree(p)
  gg.free

qexFinalize()
