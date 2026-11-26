## HYP smearing of the links of a GpuGauge on the GPU, as gauge/hypsmear2.
##
## With a_1 = alpha1/2, a_2 = alpha2/4, a_3 = alpha3/6 and P the projection
## X (X^+ X)^-1/2 of projectU:
##   V1_mu,nu = P[(1-alpha1) U_mu + a_1 S_nu(U_nu, U_mu)]
##   V2_mu,nu = P[(1-alpha2) U_mu + a_2 sum_{a != mu,nu} S_a(V1_a,b, V1_mu,b)],  b != mu,nu,a
##   V3_mu = P[(1-alpha3) U_mu + a_3 sum_{nu != mu} S_nu(V2_nu,mu, V2_mu,nu)]
##   S_nu(X, Y)(x) = X(x) Y(x+nu) X(x+mu)^+ + X(x-nu)^+ Y(x-nu) X(x-nu+mu)
## The kernels are field code on the box of the GpuGauge (comms/halogpu),
## whose halo holds the thin links after update.  Levels 1 and 2 are
## computed on the box sites of ord, then fill gives the box sites that copy
## a site or hold one computed elsewhere their values; level 3 on the local
## sites.  As in hypsmear2, a box site computes a level only where all its
## staples lie in the box, which covers every value the local level 3
## reads.  The force runs the chain rule back through the levels as force of
## hypsmear2 and ends with one reverse exchange adding the force on the halo
## sites to their owners.
##
## Box fields are [f][nb] in one allocation (GpuFields), the pairs mu != nu
## at f = ix(mu, nu).  The staple sums read their operand sites whole
## (read views, rd), and in the force every term of a staple derivative
## stands under a condition of its own: a device then loads the operands of
## each term, where it would keep the matrices shared by the terms in
## registers, and that kernel took 1.3 to 1.6 times as long on PVC.
import qex
import gauge/[hypsmear, gaugeGpu]
import comms/[gather, halogpu]
import backend/[accel, cgfield]
import physics/qcdTypes
import base/metaUtils
import std/math
export halogpu  # rd of a GpuHalos in a kernel finds the [] of its views where the program instantiates smear
getOptimPragmas()

type
  HypGpu*[V: static int] = object
    ## The box fields are allocated for the box of the GpuGauge of the first
    ## smear, with the reverse exchange; later calls take a GpuGauge with
    ## that box.
    nb*: int  # box sites of that GpuGauge, 0 before the first smear
    v1x*, v1*, v2x*, v2*: GpuFields[V, gpuType(DColorMatrixV)]  # [12][nb]: levels 1 and 2, before and after P
    v3x*: GpuFields[V, gpuType(DColorMatrixV)]  # [4][n]: level 3 before P
    cf*, c3*: GpuFields[V, gpuType(DColorMatrixV)]  # [4][nb]: force on the thin links, derivative of P at level 3
    c1*, c2*: GpuFields[V, gpuType(DColorMatrixV)]  # [12][nb]: derivatives of P at levels 1 and 2
    rx*: GpuHaloEx[float]  # cf on the box lanes of sites of other ranks, to their owners
    rq*: ptr UncheckedArray[int32]  # [nq][4n]: receive positions of rx for each local link mu*n + lane, -1 for none
    nq*: int

  M3 = array[18, float]  # 3x3 complex matrix, U_ab at 6a+2b (re) and 6a+2b+1 (im)

template ix(mu, nu: untyped): untyped = 3*mu + (if nu < mu: nu else: nu-1)

template links(lo: Layout; d: ptr UncheckedArray[float]): untyped =
  ## an array like GpuGauge.u as 4 fields
  GpuFields[lo.V, gpuType(DColorMatrixV)](f: gpuFieldView(lo, DColorMatrixV, d), st: lo.nSitesOuter)

proc newHypGpu*[V: static int](lo: Layout[V]): HypGpu[V] =
  ## HYP of the links of layout lo; the first smear allocates the device
  ## memory for the box of its GpuGauge
  discard

proc setup[V: static int](h: var HypGpu[V]; g: GpuGauge[V]) =
  ## the box fields and the reverse exchange for the box of g; collective
  tic("HypGpu setup")
  const L = siteLanes(V)
  let lo = g.lo
  let n = g.n
  h.nb = g.box.nb
  let nbo = when L == 1: h.nb div V else: h.nb  # outer sites of a box field
  proc zeros(nf, st: int): GpuFields[V, gpuType(DColorMatrixV)] =
    let m = 18*V*nf*st
    let p = cast[ptr UncheckedArray[float]](gpuMalloc(m*sizeof(float)))
    onGpu(m):
      for i in gpuRange(m): p[i] = 0.0
    GpuFields[V, gpuType(DColorMatrixV)](f: gpuFieldView(lo, DColorMatrixV, p), st: st)
  h.v1x = zeros(12, nbo)
  h.v1 = zeros(12, nbo)
  h.v2x = zeros(12, nbo)
  h.v2 = zeros(12, nbo)
  h.v3x = zeros(4, lo.nSitesOuter)
  h.cf = zeros(4, nbo)
  h.c3 = zeros(4, nbo)
  h.c1 = zeros(12, nbo)
  h.c2 = zeros(12, nbo)
  toc("fields")
  # one exchange for the 4 directions: box lane k of cf[mu] is lane
  # mu V nbo + k of cf as one field, and goes to link mu n + l of the owner
  # of its site, local lane l there
  var sl: seq[SendList]
  for mu in 0..3:
    for s in g.rev:
      sl.add SendList(sidx: int32(mu*V*nbo) + s.sidx, drank: s.drank, didx: int32(mu*n) + s.didx)
  let gr = lo.comm.makeGatherMap(sl)
  h.rx = newGpuHaloEx[float](gr, 18, 4*V*nbo, V, lo.comm, blocks = true)
  let rp = recvPos(gr, V)
  var cnt = newSeq[int32](4*n)
  for d in gr.rdest: inc cnt[d]
  h.nq = 0
  for c in cnt: h.nq = max(h.nq, int c)
  var rq = newSeq[int32](h.nq*4*n)
  for k in 0..<rq.len: rq[k] = -1
  for d in 0..<4*n: cnt[d] = 0
  for k, d in gr.rdest:
    rq[int(cnt[d])*4*n + d] = rp[k]
    inc cnt[d]
  h.rq = rq.toDevice
  toc("exchange")

proc free*[V: static int](h: var HypGpu[V]) =
  if h.nb != 0:
    for x in [h.v1x, h.v1, h.v2x, h.v2, h.v3x, h.cf, h.c3, h.c1, h.c2]: gpuFree(x.f.d.p)
    h.rx.free
    if h.rq != nil: gpuFree(h.rq)
  h = default(typeof h)

template staple(s, al, x, y, e, fnu, fmu, bnu, fmubnu: untyped) =
  ## s += al S(X, Y) = al (X(e) Y(fnu) X(fmu)^+ + X(bnu)^+ Y(bnu) X(fmubnu))
  s += al*(x[e] * y[fnu] * x[fmu].adj)
  s += al*(x[bnu].adj * y[bnu] * x[fmubnu])

template symderiv(hit, s, x, y, cx, cy, e, fnu, fmu, bnu, fmubnu, has: untyped) =
  ## s += the derivative of the staples S(X, Y) with the chains cx, cy, as
  ## symderiv of hypsmear2, the terms with has(j) for their chain site j;
  ## hit = true if a staple is there.  has is a run time test, so that every
  ## term stays a block of its own.
  if fnu.valid and fmu.valid and (has(e) or has(fnu) or has(fmu)):
    hit = true
    if has(e): s += cx[e] * y[fnu] * x[fmu].adj
    if has(fnu): s += x[e] * cy[fnu] * x[fmu].adj
    if has(fmu): s += x[e] * y[fnu] * cx[fmu].adj
  if bnu.valid and fmubnu.valid and (has(bnu) or has(fmubnu)):
    hit = true
    if has(bnu): s += (cx[bnu].adj * y[bnu] + x[bnu].adj * cy[bnu]) * x[fmubnu]
    if has(fmubnu): s += x[bnu].adj * y[bnu] * cx[fmubnu]

proc smear*[V: static int](h: var HypGpu[V]; c: HypCoefs; g: var GpuGauge[V]; fl: ptr UncheckedArray[float]) =
  ## fl = the smeared links of g.u, like g.u
  tic("hyp smear")
  if h.nb == 0: h.setup(g)
  if g.box.nb != h.nb: qexError "HypGpu: a GpuGauge with another box than at the first smear"
  g.update
  toc("exchange")
  let b = g.box
  let hu = rd(g.halos)
  let v1x = h.v1x
  let v1 = h.v1
  let v2x = h.v2x
  let v2 = h.v2
  let v3x = h.v3x
  let fv = links(g.lo, fl)
  let a1 = c.alpha1/2
  let a2 = c.alpha2/4
  let a3 = c.alpha3/6
  let m1 = 1 - c.alpha1
  let m2 = 1 - c.alpha2
  let m3 = 1 - c.alpha3
  forBox(b, 12, q, e):  # level 1
    let mu = q div 3  # q = ix(mu, nu)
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
  toc("level 1")
  b.fill(v1, 12)
  toc("fill")
  forBox(b, 12, q, e):  # level 2
    let mu = q div 3
    let nu = q - 3*mu + int(q - 3*mu >= mu)
    let fmu = b.nbrFwd(mu, e)
    if fmu.valid:
      var s {.noInit.}, r {.noInit.}: evalType(fv[0][e])
      s := m2*hu[mu][e]
      for a in 0..3:
        if a != mu and a != nu:
          let fa = b.nbrFwd(a, e)
          let ba = b.nbrBck(a, e)
          if fa.valid and ba.valid:
            let fmuba = b.nbrBck(a, fmu)
            if fmuba.valid:
              let k = 6 - mu - nu - a
              staple(s, a2, rd(v1[ix(a, k)]), rd(v1[ix(mu, k)]), e, fa, fmu, ba, fmuba)
      v2x[q][e] := s
      r.projectU s
      v2[q][e] := r
  toc("level 2")
  b.fill(v2, 12)
  toc("fill")
  forLocal(b, 4, mu, e):  # level 3
    let fmu = b.nbrFwd(mu, e)
    var s {.noInit.}, r {.noInit.}: evalType(fv[0][e])
    s := m3*hu[mu][e]
    for nu in 0..3:
      if nu != mu:
        let fnu = b.nbrFwd(nu, e)
        let bnu = b.nbrBck(nu, e)
        let fmubnu = b.nbrBck(nu, fmu)
        staple(s, a3, rd(v2[ix(nu, mu)]), rd(v2[ix(mu, nu)]), e, fnu, fmu, bnu, fmubnu)
    v3x[mu][e] := s
    r.projectU s
    fv[mu][e] := r
  toc("level 3")

proc force*[V: static int](h: HypGpu[V]; c: HypCoefs; g: GpuGauge[V]; fl, f, sg: ptr UncheckedArray[float];
                           ne: int; p: ptr UncheckedArray[float]) =
  ## p += TAH(F U^+) link by link, F the force on the thin links U = g.u of the
  ## chain e sg f on the smeared links fl of smear, e = 1 on the even and -1
  ## on the odd sites (the first ne lanes are even): for f the one link
  ## forces of outerM and sg of stagSigns, smearedOneLinkForce of staghmc_sh
  ## with the pullback of hypsmear2.  Uses the levels of the last smear, of
  ## g.u, and the halo of g it exchanged.
  tic("hyp force")
  if g.box.nb != h.nb: qexError "HypGpu: force before a smear, or a GpuGauge with another box than at the first smear"
  const L = siteLanes(V)
  let lo = g.lo
  let n = g.n
  let b = g.box
  let hu = g.halos
  let v1x = h.v1x
  let v1 = h.v1
  let v2x = h.v2x
  let v2 = h.v2
  let v3x = h.v3x
  let cf = h.cf
  let c3 = h.c3
  let c2 = h.c2
  let c1 = h.c1
  let fv = links(lo, fl)
  let ch = links(lo, f)
  let pv = links(lo, p)
  let sv = GpuFields[V, gpuType(Dvec0)](f: gpuFieldView(lo, Dvec0, sg), st: lo.nSitesOuter)  # field mu: the signs of U_mu(x)
  let a1 = c.alpha1/2
  let a2 = c.alpha2/4
  let a3 = c.alpha3/6
  let m1 = 1 - c.alpha1
  let m2 = 1 - c.alpha2
  let m3 = 1 - c.alpha3
  # a level l stores the derivative r of its P in cl, which its readers
  # scale: the chain of the level below is a_l r, the force on the thin
  # links through the same pair (1-alpha_l) r
  forLocal(b, 4, mu, e):  # level 3: c3 = r; zero on the lanes of other ranks, which it never writes
    let sc = if L*e[] < ne: 1.0 else: -1.0
    var x {.noInit.}, r {.noInit.}: evalType(fv[0][e])
    x := (sc*sv[mu][e]) * ch[mu][e]
    r.projectUderiv(fv[mu][e], v3x[mu][e], x)
    c3[mu][e] := r
  toc("level 3")
  b.fill(c3, 4)
  toc("fill")
  forBox(b, 12, q, e):  # level 2: c2 = r of the chain a3 s, s the staple sums with a chain site of this rank
    template ours(j: untyped): bool = b.owns(j)
    let mu = q div 3  # q = ix(mu, nu)
    let nu = q - 3*mu + int(q - 3*mu >= mu)
    let fmu = b.nbrFwd(mu, e)
    let fnu = b.nbrFwd(nu, e)
    let bnu = b.nbrBck(nu, e)
    let fmubnu = if fmu.valid: b.nbrBck(nu, fmu) else: fmu
    var s {.noInit.}, r {.noInit.}: evalType(fv[0][e])
    s := 0
    var hit = false
    symderiv(hit, s, rd(v2[ix(nu, mu)]), rd(v2[q]), rd(c3[nu]), rd(c3[mu]), e, fnu, fmu, bnu, fmubnu, ours)
    if hit:
      r.projectUderiv(v2[q][e], v2x[q][e], a3*s)
      c2[q][e] := r
    else:
      c2[q][e] := 0
  toc("level 2")
  b.fill(c2, 12)
  toc("fill")
  forBox(b, 12, q, e):  # level 1: c1 = r of the chain a2 s, s the staple sums
    template inBox(j: untyped): bool = j[] < b.nb  # always for a valid j
    let mu = q div 3
    let nu = q - 3*mu + int(q - 3*mu >= mu)
    let fmu = b.nbrFwd(mu, e)
    let fnu = b.nbrFwd(nu, e)
    let bnu = b.nbrBck(nu, e)
    var s {.noInit.}, r {.noInit.}: evalType(fv[0][e])
    s := 0
    var hit = false
    if fmu.valid and fnu.valid and bnu.valid and b.nbrBck(nu, fmu).valid:
      for a in 0..3:
        if a != mu and a != nu:
          let k = 6 - mu - nu - a
          let fa = b.nbrFwd(a, e)
          let ba = b.nbrBck(a, e)
          let fmuba = b.nbrBck(a, fmu)
          symderiv(hit, s, rd(v1[ix(a, nu)]), rd(v1[q]), rd(c2[ix(a, k)]), rd(c2[ix(mu, k)]), e, fa, fmu, ba, fmuba, inBox)
    if hit:
      r.projectUderiv(v1[q][e], v1x[q][e], a2*s)
      c1[q][e] := r
    else:
      c1[q][e] := 0
  toc("level 1")
  b.fill(c1, 12)
  toc("fill")
  forBox(b, 4, mu, e):  # thin links: cf = a1 s + m3 c3 + sum_nu (m2 c2 + m1 c1), s the staple sums of c1
    template inBox(j: untyped): bool = j[] < b.nb
    let fmu = b.nbrFwd(mu, e)
    var s {.noInit.}: evalType(fv[0][e])
    s := 0
    var hit = false
    for nu in 0..3:
      if nu != mu:
        let fnu = b.nbrFwd(nu, e)
        let bnu = b.nbrBck(nu, e)
        let fmubnu = if fmu.valid: b.nbrBck(nu, fmu) else: fmu
        symderiv(hit, s, rd(hu[nu]), rd(hu[mu]), rd(c1[ix(nu, mu)]), rd(c1[ix(mu, nu)]), e, fnu, fmu, bnu, fmubnu, inBox)
    s := a1*s + m3*rd(c3[mu])[e]
    for nu in 0..3:
      if nu != mu:
        s += m2*rd(c2[ix(mu, nu)])[e]
        s += m1*rd(c1[ix(mu, nu)])[e]
    cf[mu][e] := s
  toc("thin links")
  lo.comm.barrier  # peers may still read the previous force
  h.rx.pack(cast[ptr UncheckedArray[float]](cf.f.d.p))
  h.rx.start
  h.rx.wait
  toc("exchange")
  let nq = h.nq
  let rq = h.rq
  let rb = gpuFieldView(lo, DColorMatrixV, h.rx.rbuf)
  forLocal(b, 4, mu, e):  # p += TAH(F U^+), F = cf with what its lanes received
    for l in 0..<L:
      let k = L*e[] + l  # lane l of e
      for t in 0..<nq:
        let j = int rq[t*4*n + mu*n + k]
        if j >= 0: cf[mu][SiteV[1](k)] += rb[SiteV[1](j)]
    var r {.noInit.}: evalType(fv[0][e])
    r.projectTAH(rd(cf[mu])[e] * rd(hu[mu])[e].adj)
    pv[mu][e] += r
  toc("TAH")

# 3x3 complex matrices in kernels, loops unrolled so that the matrices stay
# in registers; the results may not alias the arguments; the product a b is
# mmul of gaugeGpu

proc mulAN3(r: var M3; a, b: M3) {.gpuInline.} =
  ## r = a^+ b
  forStatic i, 0, 2:
    forStatic j, 0, 2:
      var re, im = 0.0
      forStatic k, 0, 2: cmac(re, im, a[6*k+2*i], -a[6*k+2*i+1], b[6*k+2*j], b[6*k+2*j+1])
      r[6*i+2*j] = re
      r[6*i+2*j+1] = im

template adjEl(r, x: untyped; i, j, a, b, c, d, e, f, g, h: static int) =
  ## r_ij = x_ab x_cd - x_ef x_gh
  r[6*i+2*j] = x[6*a+2*b]*x[6*c+2*d] - x[6*a+2*b+1]*x[6*c+2*d+1] - x[6*e+2*f]*x[6*g+2*h] + x[6*e+2*f+1]*x[6*g+2*h+1]
  r[6*i+2*j+1] = x[6*a+2*b]*x[6*c+2*d+1] + x[6*a+2*b+1]*x[6*c+2*d] - x[6*e+2*f]*x[6*g+2*h+1] - x[6*e+2*f+1]*x[6*g+2*h]

proc adj3(r: var M3; x: M3) {.gpuInline.} =
  ## r = the adjugate of x, as adjugate
  adjEl(r, x, 0, 0, 1, 1, 2, 2, 1, 2, 2, 1)
  adjEl(r, x, 0, 1, 2, 1, 0, 2, 2, 2, 0, 1)
  adjEl(r, x, 0, 2, 0, 1, 1, 2, 0, 2, 1, 1)
  adjEl(r, x, 1, 0, 1, 2, 2, 0, 1, 0, 2, 2)
  adjEl(r, x, 1, 1, 2, 2, 0, 0, 2, 0, 0, 2)
  adjEl(r, x, 1, 2, 0, 2, 1, 0, 0, 0, 1, 2)
  adjEl(r, x, 2, 0, 1, 0, 2, 1, 1, 1, 2, 0)
  adjEl(r, x, 2, 1, 2, 0, 0, 1, 2, 1, 0, 0)
  adjEl(r, x, 2, 2, 0, 0, 1, 1, 0, 1, 1, 0)

proc det3(dr, di: var float; x, a: M3) {.gpuInline.} =
  ## dr + i di = det x = x_20 a_02 + x_21 a_12 + x_22 a_22 for a = adj x, as determinant
  dr = x[12]*a[4] - x[13]*a[5] + x[14]*a[10] - x[15]*a[11] + x[16]*a[16] - x[17]*a[17]
  di = x[12]*a[5] + x[13]*a[4] + x[14]*a[11] + x[15]*a[10] + x[16]*a[17] + x[17]*a[16]

proc fabs(x: float): float {.importc, header: "<math.h>".}  # |x| in kernels, as system's abs

proc rsqrt3(z: var M3; x: M3) {.gpuInline.} =
  ## z = (x^+ x + 1e-20)^-1/2, as projectUrsqrt: with t = x^+ x + 1e-20, its
  ## eigenvalues l_k from tr t, tr t^2 and det t as eigs3, and
  ## z = c0 + c1 t + c2 t^2 as rsqrtPHM3f
  var t {.noInit.}, t2 {.noInit.}: M3
  var det, deti: float
  mulAN3(t, x, x)
  forStatic i, 0, 2: t[8*i] += 1e-20
  mmul(t2, t, t)
  adj3(z, t)
  det3(det, deti, t, z)
  let tr = t[0] + t[8] + t[16]
  let p2 = t2[0] + t2[8] + t2[16]
  let tr3 = (1.0/3.0)*tr
  let p23 = (1.0/3.0)*p2
  let tr32 = tr3*tr3
  let q = fabs(0.5*(p23-tr32))
  let r = 0.25*tr3*(5*tr32-p2) - 0.5*det
  let sq = sqrt(q)
  let sq3 = q*sq
  let isq3 = 1.0/(if sq3 > 1.0/3e38: sq3 else: 1.0/3e38)  # eigs3 clamps 1/sq3 to 3e38
  let z1 = r*isq3
  let rsq3 = if z1 > 1.0: 1.0 elif z1 < -1.0: -1.0 else: z1
  let th = (1.0/3.0)*arccos(rsq3)
  let st = sin(th)
  let ct = cos(th)
  let sqc = sq*ct
  let sqs = 1.73205080756887729352*sq*st  # sqrt(3)
  let ll = tr3 + sqc
  let l0 = tr3 - 2*sqc
  let l1 = ll + sqs
  let l2 = ll - sqs
  let sl0 = sqrt(fabs(l0))
  let sl1 = sqrt(fabs(l1))
  let sl2 = sqrt(fabs(l2))
  let u = sl0 + sl1 + sl2
  let w = sl0 * sl1 * sl2
  let di = 1.0/(w*(sl0+sl1)*(sl0+sl2)*(sl1+sl2))
  let c0 = (w*u*u+l0*sl0*(l1+l2)+l1*sl1*(l0+l2)+l2*sl2*(l0+l1))*di
  let c1 = -(tr*u+w)*di
  let c2 = u*di
  forStatic e, 0, 17: z[e] = c1*t[e] + c2*t2[e]
  forStatic i, 0, 2: z[8*i] += c0

proc projU3(r: var M3; x: M3) {.gpuInline.} =
  ## r = x (x^+ x)^-1/2, as projectU
  var z {.noInit.}: M3
  rsqrt3(z, x)
  mmul(r, x, z)

proc usdev(r: var float; x: M3) {.gpuInline.} =
  ## r = |x^+ x - 1|^2 + |det x - 1|^2, as checkSU of a matrix
  var t {.noInit.}, a {.noInit.}: M3
  var dr, di: float
  mulAN3(t, x, x)
  forStatic i, 0, 2: t[8*i] -= 1.0
  r = 0.0
  forStatic e, 0, 17: r += t[e]*t[e]
  adj3(a, x)
  det3(dr, di, x, a)
  r += (dr - 1.0)*(dr - 1.0) + di*di

proc reunit*[V: static int](g: var GpuGauge[V]): array[2, tuple[avg, max: float]] =
  ## g.u = W exp(-i arg(det W)/3) for W = U (U^+U)^-1/2, as projectSU of the
  ## host links, and checkSU of the links before and after: with d of
  ## usdev per link, avg = sqrt(sum d/(20 links)), max = sqrt(max d/20)
  const nm = 128  # links per partial maximum
  let n = g.n
  let u = g.u
  let nl = 4*n
  let np = (nl + nm - 1) div nm
  let d = cast[ptr UncheckedArray[float]](gpuMalloc(2*nl*sizeof(float)))
  let dp = cast[ptr UncheckedArray[float]](gpuMalloc(2*np*sizeof(float)))
  onGpu(nl):
    for i in gpuRange(nl):
      let mu = i div n
      let k = i - mu*n
      let o = 18*mu*n + lo18(V, k)
      var x {.noInit.}, w {.noInit.}, a {.noInit.}: M3
      var dr, di: float
      forStatic e, 0, 17: x[e] = u[o + e*V]
      usdev(d[i], x)
      projU3(w, x)
      adj3(a, w)
      det3(dr, di, w, a)
      let p = -(1.0/3.0)*arctan2(di, dr)
      let cr = cos(p)
      let ci = sin(p)
      forStatic e, 0, 8:
        let re = cr*w[2*e] - ci*w[2*e+1]
        w[2*e+1] = cr*w[2*e+1] + ci*w[2*e]
        w[2*e] = re
      forStatic e, 0, 17: u[o + e*V] = w[e]
      usdev(d[nl + i], w)
  onGpu(2*np):
    for t in gpuRange(2*np):
      let h = t div np
      let c = t - h*np
      var m = 0.0
      for j in c*nm ..< min(nl, (c+1)*nm):
        if d[h*nl + j] > m: m = d[h*nl + j]
      dp[t] = m
  var hp = newSeq[float](2*np)
  gpuMemCpyToCpu(addr hp[0], dp, 2*np*sizeof(float))
  var s = gpuSum(i, nl, 2, [d[i], d[nl + i]])
  getDefaultComm().allReduce(addr s[0], 2)
  let c = 20.0
  let v = 4.0*float(g.lo.physVol)
  for h in 0..1:
    var m = 0.0
    for t in 0..<np: m = max(m, hp[h*np + t])
    rankMax(m)
    result[h] = (avg: sqrt(s[h]/(c*v)), max: sqrt(m/c))
  gpuFree(d)
  gpuFree(dp)
  g.fresh = false
