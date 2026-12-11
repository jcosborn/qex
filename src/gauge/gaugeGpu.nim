## Gauge links on the GPU for HMC.
##
## Links and momenta of all directions are one device array each,
## [4][n div V][18][V] in the qex SIMD layout of the gauge field, so uploads
## are plain copies: real e = 6a+2b of U_ab (e+1 its imaginary part) at site
## k of direction mu is at 18*mu*n + (k div V)*18V + e*V + k mod V.
##
## Gauge action plaq + adjplaq, as actionA and forceA with nc = 3:
##   S = c_p sum_P (1 - Re tr P/3) + c_a sum_P (1 - |tr P|^2/9)
##   F_mu(x) = TAH sum_P conj(c_p/3 + 2 c_a/9 tr P) P
## over the plaquettes P = U_mu(x) U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+ and
## U_mu(x) U_nu(x+mu-nu)^+ U_mu(x-nu)^+ U_nu(x-nu), nu != mu.  With the
## staples S, P = U_mu(x) S:
##   F_mu(x) = TAH U_mu(x) sum_S conj(c_p/3 + 2 c_a/9 tr U_mu(x) S) S
import qex
import gauge
import comms/[gather, halo, halogpu]
import backend/accel
import backend/cgfield
# Nim looks up names of the kernels of these generic procs in the program:
# the toGpu of a captured GpuSum, the views and read views of the box and
# their indices.
export accel, halogpu, cgfield
import physics/qcdTypes
import base/metaUtils
import std/strutils
getOptimPragmas()

type
  GpuGauge*[V: static int] = object
    lo*: Layout[V]
    n*: int  # local sites
    u*: ptr UncheckedArray[float]  # [4][n div V][18][V]
    fresh*: bool  # the halo of the box holds the current links
    box*: GpuBox[siteLanes(V)]  # the sites of the field kernels and their neighbors
    rev*: seq[SendList]  # the box lanes that compute sites of other ranks, to their owners
    hx*: array[4, GpuHaloEx[float]]  # lanes: the halo of the box of each direction, with blocks
    hc*: array[4, GpuHaloEx[float]]  # lanes, su3: exchanges of rows 0 and 1 of the links, 12 reals
    nr*: int  # reals per link that update exchanges: 18 with hx, 12 with hc and row 2 rebuilt into the halo of hx
    hq*: array[4, Halo[Layout[V], RawField[V,DColorMatrixV], DColorMatrixV]]  # SIMD sites: QEX's halo of each direction
    hm*: HaloMap[Layout[V]]  # SIMD sites: the map of hq, of the computing halo sites (fill gives the copies)

var haloReals* = 12
  ## Reals per link in the halo exchange of a GpuGauge made with su3: 12, rows
  ## 0 and 1, the receiver rebuilding row 2 = conj(row 0 x row 1); or 18.
var haloEarly* = true
  ## update starts the messages of its exchange before the kernels store into
  ## the peers, so that the messages travel meanwhile.

template lo18*(V, k: untyped): untyped =
  ## real 0 of site k in a link field, real e is e*V further
  (k div V)*(18*V) + k mod V

proc newGpuGauge*[V: static int](lo: Layout[V]; su3 = false): GpuGauge[V] =
  ## The links of lo on the device with the box of reach 1 and the
  ## exchanges of its halo.  With whole SIMD sites V is VLEN (the halos hold
  ## DColorMatrixV).  The box raises ValueError for a local extent 1 in a
  ## direction split over 2 ranks, where it would hold a site twice.
  ## su3: the links are in SU(3).  With lanes and haloReals = 12 the exchange
  ## then carries rows 0 and 1, while the links of the last upload were in
  ## SU(3).
  tic("newGpuGauge")
  let nd = lo.nDim
  let no = lo.nSitesOuter
  let n = V*no
  result.lo = lo
  result.n = n
  result.u = cast[ptr UncheckedArray[float]](gpuMalloc(4*18*n*sizeof(float)))
  result.nr = 18
  when siteLanes(V) == 1:
    let (b, gm, rev) = laneBox(lo)
    if haloReals notin [12, 18]: qexError "newGpuGauge: haloReals is 12 or 18"
    if su3: result.nr = haloReals
    for mu in 0..<nd:
      result.hx[mu] = newGpuHaloEx[float](gm, 18, n, V, getDefaultComm(), blocks = true)
      if result.nr == 12: result.hc[mu] = newGpuHaloEx[float](gm, 12, n, V, getDefaultComm(), blocks = true)
  else:
    static: doAssert V == VLEN, "newGpuGauge: whole SIMD sites of VLEN lanes"
    var w = newSeq[int](nd)
    for d in 0..<nd: w[d] = 1
    let hl = lo.makeHaloLayout(w, w)
    let (b, bm, rev) = siteBox(hl)
    result.hm = bm
    for mu in 0..<nd:
      let f = RawField[V,DColorMatrixV](p: cast[ptr UncheckedArray[DColorMatrixV]](addr result.u[18*mu*n]))
      result.hq[mu] = makeHalo(hl, f, DColorMatrixV)
  result.box = b
  result.rev = rev
  toc("done")

proc free*[V: static int](g: var GpuGauge[V]) =
  gpuFree(g.u)
  for mu in 0..3:
    if g.hx[mu] != nil: g.hx[mu].free
    if g.hc[mu] != nil: g.hc[mu].free
  g.box.free

proc upload*[V: static int](g: var GpuGauge[V]; d: ptr UncheckedArray[float]; f: openArray[Field]) =
  ## the links f to d, [4][n div V][18][V] as g.u.  With hc, links for g.u
  ## go by 12 reals until the next upload if every one is in SU(3) within
  ## 1e-12, |U^+ U - 1|^2 + |det U - 1|^2 <= 20e-24 as checkSU, else by 18.
  for mu in 0..3:
    gpuMemCpyToGpu(addr d[18*mu*g.n], addr f[mu][0], 18*g.n*sizeof(float))
  if d == g.u:
    g.fresh = false
    if g.hc[0] != nil:
      let u = g.linkField(g.u)
      let ur = rd(u)
      let dv = siteRed(u, e, [roMax]): [float(simdMax(ur[e].checkSU))]
      g.nr = if dv[0] <= 20e-24: 12 else: 18
      if g.nr == 18: echo "GPU gauge halo: links off SU(3) by ", sqrt(dv[0]/20.0), ", 18 reals per link"

proc download*[V: static int](g: GpuGauge[V]; f: openArray[Field]; d: ptr UncheckedArray[float]) =
  for mu in 0..3:
    gpuMemCpyToCpu(addr f[mu][0], addr d[18*mu*g.n], 18*g.n*sizeof(float))

proc newLinks*[V: static int](g: GpuGauge[V]): ptr UncheckedArray[float] =
  ## a device array like g.u, for momenta or saved links
  cast[ptr UncheckedArray[float]](gpuMalloc(4*18*g.n*sizeof(float)))

proc linkField*[V: static int](g: GpuGauge[V]; d: ptr UncheckedArray[float]): auto =
  ## the links of d, an array like g.u, as one ColorMatrix field of 4 times
  ## the sites, for code on every link alike
  static: doAssert V == VLEN
  var f = gpuFieldView(g.lo, DColorMatrixV, d)
  f.d.n = 4*f.d.n
  f.d.ne = 0
  f

proc copy*[V: static int](g: GpuGauge[V]; d, s: ptr UncheckedArray[float]) =
  ## d = s for arrays like g.u
  let df = g.linkField(d)
  let sf = g.linkField(s)
  onGpu(4*g.n):
    df := sf

proc echoHalo*[V: static int](g: GpuGauge[V]) =
  ## With lanes: the reals per link of the exchange, and the MB a rank sends
  ## per exchange, the mean over the ranks: in messages, and stored by its
  ## kernels into peers.
  when siteLanes(V) == 1:
    var b: array[2, float]
    for mu in 0..3:
      b[0] += float(8*g.nr*g.hx[mu].nsm)  # hc has the slots of hx
      b[1] += float(8*g.nr*(g.hx[mu].nsend - g.hx[mu].nsm))
    getDefaultComm().allReduce(addr b[0], 2)
    let f = 1e-6/float(nRanks)
    echo "GPU gauge halo: ", g.nr, " reals per link, MB per rank in messages ", formatFloat(f*b[0], ffDecimal, 1),
      ", into peers ", formatFloat(f*b[1], ffDecimal, 1)

proc halos*[V: static int](g: GpuGauge[V]): GpuHalos[V, gpuType(DColorMatrixV)] =
  ## g.u with the halo of the box, for kernels on g.box; current after update
  type T = gpuType(DColorMatrixV)
  result.f = gpuFieldView(g.lo, DColorMatrixV, g.u)
  when siteLanes(V) == 1:
    for mu in 0..3: result.h[mu] = cast[ptr UncheckedArray[T]](g.hx[mu].rbuf)
    result.nh = (g.box.nb - g.box.n) div V
  else:
    for mu in 0..3: result.h[mu] = cast[ptr UncheckedArray[T]](addr g.hq[mu].halo[0])
    result.nh = g.box.nb - g.box.n

proc mrow2*(m: var array[18, float]) {.gpuInline.} =
  ## row 2 = conj(row 0 x row 1), for m in SU(3)
  forStatic b, 0, 2:
    const b1 = (b+1) mod 3
    const b2 = (b+2) mod 3
    m[12+2*b] = m[2*b1]*m[6+2*b2] - m[2*b1+1]*m[7+2*b2] - m[2*b2]*m[6+2*b1] + m[2*b2+1]*m[7+2*b1]
    m[13+2*b] = m[2*b2]*m[7+2*b1] + m[2*b2+1]*m[6+2*b1] - m[2*b1]*m[7+2*b2] - m[2*b1+1]*m[6+2*b2]

proc update*[V: static int](g: var GpuGauge[V]) =
  ## Exchanges the halo of the box of g.u.  The barrier keeps a peer from
  ## rewriting a halo while a kernel of this rank still reads the previous
  ## one.  With g.nr = 12 the exchange carries rows 0 and 1 of each link,
  ## and row 2 = conj(row 0 x row 1) here: the owner's row 2 but for the
  ## drift of its link off SU(3) since the upload.
  if g.fresh: return
  tic("gauge halo")
  getDefaultComm().barrier
  when siteLanes(V) == 1:
    template u(mu: int): untyped = cast[ptr UncheckedArray[float]](addr g.u[18*mu*g.n])
    let x = if g.nr == 12: g.hc else: g.hx
    if haloEarly:
      for mu in 0..3: x[mu].pack(u(mu), 18, spMsg)
      for mu in 0..3: x[mu].start(spMsg)
      for mu in 0..3: x[mu].pack(u(mu), 18, spPeer)
      for mu in 0..3: x[mu].start(spPeer)
    else:
      for mu in 0..3: x[mu].pack(u(mu), 18)
      for mu in 0..3: x[mu].start
    for mu in 0..3: x[mu].wait
    if g.nr == 12:  # the halo of hx = the rows 0 and 1 received, and row 2
      for mu in 0..3:
        let np = g.hc[mu].nrecv
        let r = g.hc[mu].rbuf
        let h = g.hx[mu].rbuf
        onGpuQueue(np):
          for p in gpuRange(np):
            let o = p mod V + (p div V)*(12*V)
            let q = p mod V + (p div V)*(18*V)
            var m {.noInit.}: array[18, float]
            forStatic c, 0, 11: m[c] = r[o + c*V]
            mrow2(m)
            forStatic c, 0, 17: h[q + c*V] = m[c]
      gpuWaitAsync()  # the halo is whole on return
  else:
    for mu in 0..3: g.hq[mu].update(g.hm, getDefaultComm())
    g.box.fill(g.halos)
  g.fresh = true
  toc("done")

template forLinks*[V: static int](g: var GpuGauge[V]; mu, e: untyped; body: untyped) =
  ## body for the link of each direction mu and local site e of g.box
  ## (SiteV[siteLanes(V)]), in the order of forLocal.  body may read g.u at
  ## e, x+-nu and x+mu-nu, which update makes current first.
  block:
    g.update
    forLocal(g.box, 4, mu, e): body

# 3x3 complex matrices as 18 reals, U_ab at 6a+2b (re) and 6a+2b+1 (im), for
# the array kernels of physics/stagGpu

proc mload*(m: var array[18, float]; u: ptr UncheckedArray[float]; o, st: int) {.gpuInline.} =
  forStatic i, 0, 17: m[i] = u[o + i*st]

proc mtah*(r: var array[18, float]; a: array[18, float]) {.gpuInline.} =
  ## r = (a - a^+)/2 - tr(a - a^+)/6
  let t = (a[1] + a[9] + a[17])*(1.0/3.0)
  forStatic i, 0, 2:
    forStatic j, 0, 2:
      when i == j:
        r[8*i] = 0.0
        r[8*i+1] = a[8*i+1] - t
      else:
        r[6*i+2*j] = 0.5*(a[6*i+2*j] - a[6*j+2*i])
        r[6*i+2*j+1] = 0.5*(a[6*i+2*j+1] + a[6*j+2*i+1])

proc actionA*[V: static int](g: var GpuGauge[V]; c: GaugeActionCoeffs): float =
  ## the gauge action plaq + adjplaq of g.u, as actionA, which also rejects
  ## rect and pgm
  requireAdjoint(c, "actionA")
  g.update
  let b = g.box
  let h = rd(g.halos)
  let pl = siteRed(h.x.f, e, [roSum, roSum]):  # sum_P Re tr P, sum_P |tr P|^2
    var a, q = 0.0
    for mu in 1..3:
      for nu in 0..<mu:
        let t = plaqTr(h, b, e, mu, nu)
        a += simdSum(t.re)
        q += simdSum(t.norm2)
    [a, q]
  # 3 a0 - sum and 9 a0 - sum are exactly 0 on unit links.  a0 - sum/3 is
  # a0 2^-54 there where the compiler fuses it: 3 fl(1/3) = 1 - 2^-54.
  let a0 = 6.0*float(g.lo.physVol)
  c.plaq*(3.0*a0 - pl[0])/3.0 + c.adjplaq*(9.0*a0 - pl[1])/9.0

proc plaq*[V: static int](g: var GpuGauge[V]): float =
  ## average Re tr P/3
  let c = GaugeActionCoeffs(plaq: 1.0)
  1.0 - g.actionA(c)/(6.0*float(g.lo.physVol))

proc plaqs*[V: static int](g: var GpuGauge[V]): array[2, float] =
  ## average Re tr P/3 over the planes (mu, nu) with mu < 3 and with mu = 3,
  ## nu < mu, as the ss and st of MEASplaq in staghmc_sh
  g.update
  let b = g.box
  let h = rd(g.halos)
  let pl = siteRed(h.x.f, e, [roSum, roSum]):
    var a, q = 0.0
    for mu in 1..3:
      for nu in 0..<mu:
        let t = simdSum(plaqTr(h, b, e, mu, nu).re)
        if mu < 3: a += t
        else: q += t
    [a, q]
  let d = 9.0*float(g.lo.physVol)
  [pl[0]/d, pl[1]/d]


proc ploop*[V: static int](g: GpuGauge[V]; w: var GpuGauge[V]; t: ptr UncheckedArray[float]): array[4, tuple[re, im: float]] =
  ## the Polyakov loop of each direction mu, tr prod_k U_mu(x + k mu)/3
  ## averaged over x, as wline of the host links: w.u = W_mu, W_mu = U_mu(x)
  ## W_mu(x+mu) L_mu - 1 times from W_mu = U_mu, t scratch like g.u
  type T = gpuType(DColorMatrixV)
  let pg = g.lo.physGeom
  let l0 = pg[0]
  let l1 = pg[1]
  let l2 = pg[2]
  let l3 = pg[3]
  let b = w.box
  let wh = w.halos
  let uv = GpuFields[V,T](f: gpuFieldView(g.lo, DColorMatrixV, g.u), st: g.lo.nSitesOuter)
  let tv = GpuFields[V,T](f: gpuFieldView(g.lo, DColorMatrixV, t), st: g.lo.nSitesOuter)
  g.copy(w.u, g.u)
  for it in 1..<max(max(l0, l1), max(l2, l3)):
    w.fresh = false
    forLinks(w, mu, e):
      let lm = if mu == 0: l0 elif mu == 1: l1 elif mu == 2: l2 else: l3
      if it < lm: tv[mu][e] := uv[mu][e] * wh[mu][b.nbrFwd(mu, e)]
      else: tv[mu][e] := wh[mu][e]
    g.copy(w.u, t)
  let s = siteRed(wh.f, e, [roSum, roSum, roSum, roSum, roSum, roSum, roSum, roSum]):
    var a {.noInit.}: array[8, float]
    for mu in 0..3:
      let c = trace(wh[mu][e])
      a[2*mu] = simdSum(c.re)
      a[2*mu+1] = simdSum(c.im)
    a
  let f = 1.0/(3.0*float(g.lo.physVol))
  for mu in 0..3: result[mu] = (re: f*s[2*mu], im: f*s[2*mu+1])
  w.fresh = false

proc forceA*[V: static int](g: var GpuGauge[V]; c: GaugeActionCoeffs; p: ptr UncheckedArray[float]; t: float) =
  ## p -= t F for the gauge force F of plaq + adjplaq, as forceA, which also
  ## rejects rect and pgm
  requireAdjoint(c, "forceA")
  tic("gauge force")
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
  toc("done")

proc expUpdate*[V: static int](g: var GpuGauge[V]; p: ptr UncheckedArray[float]; t: float) =
  ## g.u = exp(t p) g.u link by link, as axexpmuly
  tic("gauge exp")
  let u = g.linkField(g.u)
  let q = g.linkField(p)
  onGpu(4*g.n, 16):
    for e in items(u):
      u[e] := expAH(t*q[e]) * u[e]
  g.fresh = false
  toc("done")

proc norm2*[V: static int](g: GpuGauge[V]; p: ptr UncheckedArray[float]): float =
  ## global sum of |p|^2 over the links, p like g.u
  g.linkField(p).norm2
