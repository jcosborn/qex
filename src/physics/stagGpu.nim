## Staggered even-odd CG with the links, vectors and halo exchanges on the GPU.
##
## Device fields keep the qex SIMD layout of the gauge field, V lanes per
## outer site and even outer sites first: real c of site k at
## (k div V)*6V + c*V + k mod V, so neighboring threads read neighboring
## reals and the even part is the first 6*ne reals.  Links are blocked the
## same way with nl reals per link: 18; rows 0 and 1 only, 12, for links
## s W with W in SU(3) and s = +-1, rebuilding row 2 = s conj(row 0 x row 1);
## or rows 0 and 1 and d = det U, 14, for unitary links U, as HYP smeared
## ones, rebuilding row 2 = d conj(row 0 x row 1).
## Neighbor index j < n is a local site, possibly in another lane; j >= n is
## remote site j-n in the receive buffer of the exchange for that parity.
##
##   A x_e = 4 m^2 x_e - D_eo D_oe x_e,  D x = sum_mu U_mu(x) x(x+mu) - U_mu(x-mu)^+ x(x-mu)
##
## as stagD2ee.  The kernel producing a field also stores its boundary sites
## in the halo buffers of the neighbors, so a hop is: wait for the neighbors,
## then one kernel over the sites of the output parity.
##
## CG uses the Chronopoulos-Gear recurrence, one global sum per iteration:
##   p = r + beta p,  s = w + beta s,  x += alpha p,  r -= alpha s,  w = A r
##   gamma' = r.r,  delta = w.r,  beta = gamma'/gamma,
##   alpha = gamma'/(delta - beta gamma'/alpha)
## The second hop of A r sums both dot products and sends the boundary of w.
## Each rank then updates its halo copies of s and r with the same formulas,
## so the first hop needs no exchange, and the w exchange runs during the
## global sum.  With split, the second hop first runs on the even sites
## with local neighbors only, while the host waits for the exchange of t.
import std/[algorithm, macros]
import qex
import physics/qcdTypes
import solvers/solverBase
import backend/accel
from backend/cgfield import siteLanes
import comms/[halo, halogpu]
import gauge/gaugeGpu
import base/metaUtils
import times
getOptimPragmas()

const nBatch* {.intdefine.} = 3  # systems per hop in solveM of several systems; 3 beat 4, 6 and 8 on PVC
const hopFma {.booldefine.} = false  # hops of one system and forceM's link product by cmac, as the batched hops (docs/gpu_backends.md)
var hopSplit* = -1  ## CG second hop split around the exchange: 1 always, 0 never, -1 with off-node neighbors

type StagWork* = object
  ## Per-rank host counters, enabled by -d:stagWorkCount for benchmarks.
  launches*, sites32*, sites64*, starts32*, starts64*, reductions*: int
var stagWork*: StagWork

template countHop(T: typedesc; sites, systems: int) =
  when defined(stagWorkCount):
    inc stagWork.launches
    when T is float32: stagWork.sites32 += sites*systems
    else: stagWork.sites64 += sites*systems

template countStart(T: typedesc) =
  when defined(stagWorkCount):
    when T is float32: inc stagWork.starts32
    else: inc stagWork.starts64

type
  StagGpu*[V: static int; T] = object
    lo*: Layout[V]
    n*, ne*: int  # local sites, even sites
    nl*: int  # reals per link: 18, or 12 or 14 with row 2 rebuilt in the kernels
    lf*, lb*: ptr UncheckedArray[T]  # [4][n div V][nl][V]: U_mu(x), U_mu(x-mu) or nil, both in forward orientation
    lh*: array[2, ptr UncheckedArray[T]]  # without lb, [nl][s.ex[1-q].nrecv]: forward U_mu(x-mu) at the receive position of a remote x-mu, x of parity q; on the CPU backend in the layout of a link field, see lhAt
    nbr*: ptr UncheckedArray[int32]  # [8][n]: x+mu, then x-mu, with the link signs for nl = 12
    ex*: array[2, GpuHaloEx[T]]  # exchange of the sites of each parity
    red*: ptr UncheckedArray[float]  # [2][ne] dot products of the sites for sumFixed, then its workspace
    hred*: ptr UncheckedArray[float]  # [2*sumHost] pinned host buffer of sumFixed
    vec*: array[9, ptr UncheckedArray[T]]  # work vectors, 6*n reals each
    rh*, sh*: ptr UncheckedArray[T]  # CG halo copies of r and s, as s.ex[0].rbuf
    ord*: ptr UncheckedArray[int32]  # even sites, the ones with remote neighbors first, then the nin with local ones only
    nin*: int
    nbo*, ordo*: ptr UncheckedArray[int32]  # CPU backend, for kernels on SIMD vectors: [8][n div V] neighbors of the outer sites as V e + p, e the outer site (halo sites from n div V on) whose lane l xor p is the neighbor of lane l; ord by outer sites
    split*: bool  # second hop of the CG in two kernels around the exchange of t
    fixed*: bool  # the CG sums its dot products in a fixed order (sumFixed), else exactly (SumX); both repeat bit for bit
    sx*, sxB*: SumX  # the exact dot products of one system and of the nBatch systems
    recon64*: bool  # reconstruct compressed FP32 links in FP64, then round row 2 to FP32
    reconFma*: bool  # FP32 cross product with explicit fused multiply-add operations
    ctrl*: CgControl
    exB*: array[2, GpuHaloEx[T]]  # with batch, the exchanges of nBatch systems, system j in components 6j..6j+5
    redB*: ptr UncheckedArray[float]  # [2*nBatch][ne] dot products of the systems and sites for sumFixed, then its workspace
    hredB*: ptr UncheckedArray[float]  # [2*nBatch*sumHost] pinned host buffer of sumFixed
    vecB*: array[7, ptr UncheckedArray[T]]  # work vectors of nBatch systems, 6*nBatch*n reals each
    rhB*, shB*: ptr UncheckedArray[T]  # CG halo copies of r and s of nBatch systems, as s.exB[0].rbuf
  CgResult = object
    its, nres: array[nBatch,int]
    r2: array[nBatch,float]

proc cgR[V: static int](s: StagGpu[V,float64]; ss: StagGpu[V,float32];
                        x,b: array[nBatch,ptr UncheckedArray[float64]];
                        m,stop: array[nBatch,float]; mits: array[nBatch,int];
                        act,verb: int; bat: static bool): CgResult

proc solveA[V: static int](s: StagGpu[V,float]; x, q: ptr UncheckedArray[float]; m, r2stop: float; maxits: int;
                           ss: ptr StagGpu[V,float32]; r2in: float; verb: int): tuple[its,nres: int]

proc refineEE[V: static int](s: StagGpu[V,float64]; ss: ptr StagGpu[V,float32]; x, b: ptr UncheckedArray[float64];
                             m, stop, r2in: float; maxits, verb: int): tuple[its,nres,nupd: int,r2: float]

proc innerGeom*(lat, rg: seq[int]; v: int): seq[int] =
  ## Lanes in the dimensions not split across ranks first, then the largest
  ## local extent, at most 2 per dimension as qex lays out; the extent per
  ## lane stays even, so lanes share parity.
  result = newSeq[int](lat.len)
  for d in 0..<lat.len: result[d] = 1
  var k = v
  while k > 1:
    var best = -1
    for d in 0..<lat.len:
      let e = lat[d] div rg[d] div result[d]
      if result[d] == 1 and e mod 4 == 0 and (best < 0 or (rg[d] == 1, e) > (rg[best] == 1, lat[best] div rg[best] div result[best])):
        best = d
    if best < 0: qexError("no inner geometry for ", v, " lanes")
    result[best] *= 2
    k = k div 2

template vo(V, k: untyped): untyped =
  ## real 0 of site k in a vector field, real c is c*V further
  (k div V)*(6*V) + k mod V

template uo(V, k, nl: untyped): untyped =
  ## real 0 of site k in a link field, real e is e*V further
  (k div V)*(nl*V) + k mod V

template lhAt(V, p, nl: untyped): untyped =
  ## real 0 of the halo link at receive position p of s.lh; real e is e
  ## times lhSt further.  On the CPU backend the exchanges of a StagGpu keep
  ## their halo as sites, and so does s.lh.
  when backendIsCpu: uo(V, p, nl) else: p

template lhSt(V, nr: untyped): untyped =
  when backendIsCpu: V else: nr

template mdet(dr, di, m: untyped) =
  ## dr + i di = det m = sum_b m_2b (row 0 x row 1)_b, m as for load
  var dr, di = 0.0
  forStatic b, 0, 2:
    const b1 = (b+1) mod 3
    const b2 = (b+2) mod 3
    let xr = m[2*b1]*m[6+2*b2] - m[2*b1+1]*m[7+2*b2] - m[2*b2]*m[6+2*b1] + m[2*b2+1]*m[7+2*b1]
    let xi = m[2*b2]*m[7+2*b1] + m[2*b2+1]*m[6+2*b1] - m[2*b1]*m[7+2*b2] - m[2*b1+1]*m[6+2*b2]
    dr += m[12+2*b]*xr + m[13+2*b]*xi
    di += m[13+2*b]*xr - m[12+2*b]*xi

const stagReals* = when backendIsCpu and gpuSimd: 14 else: 12
  ## The compressed links to ask newStagGpu for: 12 reals where the hops run
  ## lane by lane, 14 where they run on SIMD vectors, whose lanes share a
  ## neighbor table and so have no sign of their own.

proc newStagGpu*[V: static int; E](g: openArray[Field[V,E]]; T: typedesc; reals = stagReals; fwd = -1;
                                   batch = false; recon64 = false; reconFma = false): StagGpu[V,T] =
  ## g are the phased links, as for newStag.  With reals = 12, if every link
  ## is s W with W in SU(3) and s = +-1, the device keeps rows 0 and 1 and
  ## the kernels rebuild row 2 = s conj(row 0 x row 1), with s in the sign of
  ## the neighbor index: j for s = 1, -1-j for s = -1.  With reals = 14 (or
  ## 12 when the links are not so), if every link is unitary, the device
  ## keeps rows 0 and 1 and d = det U, and the kernels rebuild row 2 =
  ## d conj(row 0 x row 1).  Otherwise all 18 reals.  With fwd = 1 the
  ## device keeps U_mu(x) only and a hop reads U_mu(x-mu) at x-mu, half the
  ## memory; fwd = -1 does so when both would take over 128 MB, as they
  ## would no longer stay in the L2 cache of a PVC tile between the hops.
  ## With batch, also the buffers of solveM of several systems.
  ## recon64 uses FP64 intermediates for FP32 row reconstruction only.
  tic("newStagGpu")
  let lo = g[0].l
  let nd = lo.nDim
  let no = lo.nSitesOuter
  let n = V*no
  result.lo = lo
  result.n = n
  result.ne = V*lo.nEvenOuter
  result.recon64 = recon64
  result.reconFma = reconFma
  result.ctrl = cgControl("gpu")
  let c = getDefaultComm()
  var w = newSeq[int](nd)
  for d in 0..<nd: w[d] = 1
  let hl = lo.makeHaloLayout(w, w)
  toc("layout")

  var off = newSeq[int32](nd)
  var offs = newSeq[seq[int32]](0)
  for mu in 0..<nd:
    off[mu] = 1
    offs.add off
    off[mu] = -1
    offs.add off
    off[mu] = 0
  var nb = newSeq[int32](2*nd*n)
  var nbo = newSeq[int32](if backendIsCpu: 2*nd*no else: 0)
  for p in 0..1:  # parity of the sites sent
    let hm = hl.makeHaloMap(c, offs, p, sites = false)
    result.ex[p] = newGpuHaloEx[T](hm.gather, 6, n, V, c, sites = true)
    if batch: result.exB[p] = newGpuHaloEx[T](hm.gather, 6*nBatch, n, V, c, sites = true)
    let src = hl.haloSource(hm.gather, sites = true)
    when backendIsCpu:
      let hp = haloSites(hm.gather, V)
    let q = 1 - p
    let o0 = if q == 0: 0 else: lo.nEvenOuter
    let o1 = if q == 0: lo.nEvenOuter else: no
    for o in o0..<o1:
      for mu in 0..<nd:
        for fb in 0..1:
          let e = int(if fb == 0: hl.neighborFwd[mu][o] else: hl.neighborBck[mu][o])
          for l in 0..<V:
            nb[(fb*nd+mu)*n + V*o + l] = if e < no: int32(V*e + l) else: src[V*(e-no) + l]
          when backendIsCpu:
            # the outer site with the neighbors of all lanes: a site of the
            # halo of the exchange, or a local one, with its lanes swapped
            # where the halo site copies this rank
            if e >= no and hp[V*(e-no)] >= 0:
              nbo[(fb*nd+mu)*no + o] = int32(n + hp[V*(e-no)])
            else:
              let j0 = int nb[(fb*nd+mu)*n + V*o]
              let pm = j0 mod V
              var ok = (pm and (pm-1)) == 0  # one swap, which perm does
              for l in 0..<V:
                ok = ok and int(nb[(fb*nd+mu)*n + V*o + l]) == (j0 div V)*V + (pm xor l)
              if not ok:
                qexError("newStagGpu: the neighbors of the lanes of outer site ", o, " are no outer site with one swap of its lanes")
              nbo[(fb*nd+mu)*no + o] = int32 j0
  var ord, bnd: seq[int32]
  when backendIsCpu:
    # by outer sites, for the kernels on SIMD vectors: the ones with a
    # neighbor in the halo of an exchange first
    var oo, bo: seq[int32]
    for o in 0..<lo.nEvenOuter:
      var rem = false
      for d in 0..<2*nd: rem = rem or nbo[d*no + o] >= n
      if rem: bo.add int32(o) else: oo.add int32(o)
    bo.add oo
    for o in bo:
      for l in 0..<V: bnd.add int32(V*o + l)
    result.nin = V*oo.len
    result.ordo = bo.toDevice
    result.nbo = nbo.toDevice
  else:
    for k in 0..<result.ne:
      var rem = false
      for d in 0..<2*nd: rem = rem or nb[d*n + k] >= n
      if rem: bnd.add int32(k) else: ord.add int32(k)
    result.nin = ord.len
  result.ord = (bnd & ord).toDevice  # remote neighbors first: the remote stores of a hop drain while the interior computes
  result.split = hopSplit > 0 or hopSplit < 0 and result.nin < result.ne and
                 false in result.ex[1].rpeer
  toc("neighbors")

  # Both caches keep forward-oriented links.  Reconstructing an independently
  # compressed adjoint would not give the adjoint of the reconstructed link.
  # lk[18*((fb*nd + mu)*n + k) + 6a+2b]: U_mu(x) or U_mu(x-mu).
  var lk = newSeq[float](2*nd*18*n)
  var sg = newSeq[int8](2*nd*n)
  var dt = newSeq[float](2*2*nd*n)
  var bad = [0.0, 0.0]  # links not s W, not unitary
  type U = eval(index(E, type(asSimd(0))))
  var u {.noInit.}: U
  template put(fb, mu, k: int) =
    let i = (fb*nd + mu)*n + k
    var m {.noInit.}: array[18, float]
    for a in 0..2:
      for b in 0..2:
        m[6*a + 2*b] = float(u[a,b].re)
        m[6*a + 2*b + 1] = float(u[a,b].im)
    mdet(dr, di, m)
    var dp, dm, du, nn = 0.0
    for b in 0..2:  # xr + i xi = conj(row 0 x row 1)_b
      let b1 = (b+1) mod 3
      let b2 = (b+2) mod 3
      let xr = m[2*b1]*m[6+2*b2] - m[2*b1+1]*m[7+2*b2] - m[2*b2]*m[6+2*b1] + m[2*b2+1]*m[7+2*b1]
      let xi = m[2*b2]*m[7+2*b1] + m[2*b2+1]*m[6+2*b1] - m[2*b1]*m[7+2*b2] - m[2*b1+1]*m[6+2*b2]
      let pr = m[12+2*b] - xr
      let pi = m[13+2*b] - xi
      let mr = m[12+2*b] + xr
      let mi = m[13+2*b] + xi
      let ur = m[12+2*b] - (dr*xr - di*xi)
      let ui = m[13+2*b] - (dr*xi + di*xr)
      dp += pr*pr + pi*pi
      dm += mr*mr + mi*mi
      du += ur*ur + ui*ui
      nn += m[12+2*b]*m[12+2*b] + m[13+2*b]*m[13+2*b]
    for e in 0..17: lk[18*i + e] = m[e]
    dt[2*i] = dr
    dt[2*i+1] = di
    sg[i] = if dp <= dm: 1 else: -1
    if min(dp, dm) > 1e-24*nn: bad[0] += 1  # row 2 off by more than 1e-12
    if du > 1e-24*nn: bad[1] += 1
  for mu in 0..<nd:
    off[mu] = -1
    let hm = hl.makeHaloMap(c, @[off])
    off[mu] = 0
    let h = makeHalo(hl, g[mu])
    h.update(hm, c)
    for o in 0..<no:
      let e = hl.neighborBck[mu][o]
      for l in 0..<V:
        u := g[mu]{V*o+l}
        put(0, mu, V*o+l)
        u := h[e][asSimd(l)]
        put(1, mu, V*o+l)
  c.allReduce(addr bad[0], 2)
  when defined(stagWorkCount): inc stagWork.reductions
  let nl = if reals == 12 and bad[0] == 0: 12 elif reals <= 14 and bad[1] == 0: 14 else: 18
  result.nl = nl
  template lv(i, e: int): float =
    ## real e of link i with nl reals
    if nl == 14 and e >= 12: dt[2*i + e - 12] else: lk[18*i + e]
  # the CPU backend reads half the links with the forward ones alone
  let fw = fwd > 0 or fwd < 0 and (backendIsCpu or 2*nd*nl*n*sizeof(T) > 128 shl 20)
  var lf = newSeq[T](nd*nl*n)
  var lb = newSeq[T](if fw: 0 else: nd*nl*n)
  for mu in 0..<nd:
    for k in 0..<n:
      let o = nl*mu*n + uo(V, k, nl)
      for e in 0..<nl:
        lf[o + e*V] = T(lv(mu*n + k, e))
        if not fw: lb[o + e*V] = T(lv((nd + mu)*n + k, e))
  result.lf = lf.toDevice
  result.lb = lb.toDevice
  if fw:
    for q in 0..1:
      let nr = result.ex[1-q].nrecv
      var lh = newSeq[T](nl*nr)
      for k in (if q == 0: 0 else: result.ne) ..< (if q == 0: result.ne else: n):
        for mu in 0..<nd:
          when backendIsCpu:  # every lane of a halo site, for the kernels on SIMD vectors
            let eo = int(nbo[(nd+mu)*no + k div V]) div V
            let j = if eo >= no: V*eo + k mod V else: 0
          else:
            let j = int nb[(nd+mu)*n + k]
          if j >= n:
            for e in 0..<nl: lh[lhAt(V, j-n, nl) + e*lhSt(V, nr)] = T(lv((nd + mu)*n + k, e))
      result.lh[q] = lh.toDevice
  if nl == 12:
    for i in 0..<nb.len:
      if sg[i] < 0: nb[i] = -1 - nb[i]
  result.nbr = nb.toDevice
  toc("links")

  result.red = newSeq[float](2*result.ne + 2*(result.ne div 15 + 16)).toDevice
  result.hred = cast[ptr UncheckedArray[float]](gpuMallocHost(2*sumHost*sizeof(float)))
  result.sx = newSumX(2, result.ne)
  for i in 0..<result.vec.len:
    result.vec[i] = cast[ptr UncheckedArray[T]](gpuMalloc(6*n*sizeof(T)))
  let nh = max(1, 6*result.ex[0].nrecv)
  result.rh = cast[ptr UncheckedArray[T]](gpuMalloc(nh*sizeof(T)))
  result.sh = cast[ptr UncheckedArray[T]](gpuMalloc(nh*sizeof(T)))
  if batch:
    result.redB = newSeq[float](2*nBatch*result.ne + 2*nBatch*(result.ne div 15 + 16)).toDevice
    result.hredB = cast[ptr UncheckedArray[float]](gpuMallocHost(2*nBatch*sumHost*sizeof(float)))
    result.sxB = newSumX(2*nBatch, result.ne)
    for i in 0..<result.vecB.len:
      result.vecB[i] = cast[ptr UncheckedArray[T]](gpuMalloc(6*nBatch*n*sizeof(T)))
    result.rhB = cast[ptr UncheckedArray[T]](gpuMalloc(nBatch*nh*sizeof(T)))
    result.shB = cast[ptr UncheckedArray[T]](gpuMalloc(nBatch*nh*sizeof(T)))
  toc("vectors")

proc free*[V: static int; T](s: var StagGpu[V,T]) =
  for p in [s.lf, s.lb, s.lh[0], s.lh[1], s.rh, s.sh]:
    if p != nil: gpuFree(p)
  gpuFree(s.nbr)
  gpuFree(s.ord)
  for p in [s.nbo, s.ordo]:
    if p != nil: gpuFree(p)
  gpuFree(s.red)
  gpuFreeHost(s.hred)
  s.sx.free
  for p in s.vec: gpuFree(p)
  for p in 0..1: s.ex[p].free
  if s.redB != nil:
    s.sxB.free
    gpuFree(s.redB)
    for p in [s.rhB, s.shB]: gpuFree(p)
    gpuFreeHost(s.hredB)
    for p in s.vecB: gpuFree(p)
    for p in 0..1: s.exB[p].free

proc load[T](m: var array[18,T]; u: ptr UncheckedArray[T]; o, st: int; e: T; nl: static int; r64: static bool = false; fm: static bool = false) {.gpuInline, instShell.} =
  ## m[6a+2b] (re), m[6a+2b+1] (im) = U_ab from u[o + (6a+2b)*st], ...; for
  ## nl = 12 rows 0 and 1 only, row 2 = e conj(row 0 x row 1); for nl = 14
  ## rows 0 and 1 and d = det U at reals 12 and 13, row 2 = d conj(row 0 x row 1)
  when nl == 18:
    forStatic i, 0, 17: m[i] = u[o + i*st]
  else:
    type M = T
    when r64:
      type R = (when T is SomeNumber: float64 else: gpuElem(float64, numNumbers(T)))
    else:
      type R = M
    forStatic i, 0, 11: m[i] = u[o + i*st]
    when nl == 14:
      let dr = gpuTo(R, u[o + 12*st])
      let di = gpuTo(R, u[o + 13*st])
    forStatic b, 0, 2:
      const b1 = (b+1) mod 3
      const b2 = (b+2) mod 3
      when fm:
        let tr = fmadd(-m[2*b2+1],m[7+2*b1],m[2*b2]*m[6+2*b1])
        let ti = fmadd(m[2*b2+1],m[6+2*b1],m[2*b2]*m[7+2*b1])
        let cr = fmadd(m[2*b1],m[6+2*b2],-tr)
        let ci = fmadd(m[2*b1],m[7+2*b2],-ti)
        let xr = fmadd(-m[2*b1+1],m[7+2*b2],cr)
        let xi = -fmadd(m[2*b1+1],m[6+2*b2],ci)
      else:
        template r(k: int): R = gpuTo(R, m[k])
        let xr = r(2*b1)*r(6+2*b2) - r(2*b1+1)*r(7+2*b2) - r(2*b2)*r(6+2*b1) + r(2*b2+1)*r(7+2*b1)
        let xi = r(2*b2)*r(7+2*b1) + r(2*b2+1)*r(6+2*b1) - r(2*b1)*r(7+2*b2) - r(2*b1+1)*r(6+2*b2)
      when nl == 12:
        m[12+2*b] = gpuTo(M, gpuTo(R, e)*xr)
        m[13+2*b] = gpuTo(M, gpuTo(R, e)*xi)
      elif fm:
        m[12+2*b] = fmadd(-xi,di,xr*dr)
        m[13+2*b] = fmadd(xi,dr,xr*di)
      else:
        m[12+2*b] = gpuTo(M, dr*xr - di*xi)
        m[13+2*b] = gpuTo(M, dr*xi + di*xr)

proc hopm[N: static int; T](acc: var array[N,T]; m: array[18,T]; v: array[6,T]; j: static int; f: static bool) {.gpuInline, instShell.} =
  ## acc_j += m v, m of 18 reals, v the 6 reals of system j; with f by cmac
  forStatic r, 0, 2:
    when f:
      forStatic b, 0, 2: cmac(acc[6*j+2*r], acc[6*j+2*r+1], m[6*r+2*b], m[6*r+2*b+1], v[2*b], v[2*b+1])
    else:
      var wr = m[6*r]*v[0] - m[6*r+1]*v[1]
      var wi = m[6*r]*v[1] + m[6*r+1]*v[0]
      forStatic b, 1, 2:
        wr += m[6*r+2*b]*v[2*b] - m[6*r+2*b+1]*v[2*b+1]
        wi += m[6*r+2*b]*v[2*b+1] + m[6*r+2*b+1]*v[2*b]
      acc[6*j+2*r] += wr
      acc[6*j+2*r+1] += wi

proc hopAm[N: static int; T](acc: var array[N,T]; m: array[18,T]; v: array[6,T]; j: static int; f: static bool) {.gpuInline, instShell.} =
  ## acc_j -= m^+ v; with f by cmac
  forStatic a, 0, 2:
    when f:
      forStatic b, 0, 2: cmac(acc[6*j+2*a], acc[6*j+2*a+1], -m[6*b+2*a], m[6*b+2*a+1], v[2*b], v[2*b+1])
    else:
      var wr = m[2*a]*v[0] + m[2*a+1]*v[1]
      var wi = m[2*a]*v[1] - m[2*a+1]*v[0]
      forStatic b, 1, 2:
        wr += m[6*b+2*a]*v[2*b] + m[6*b+2*a+1]*v[2*b+1]
        wi += m[6*b+2*a]*v[2*b+1] - m[6*b+2*a+1]*v[2*b]
      acc[6*j+2*a] -= wr
      acc[6*j+2*a+1] -= wi

template swapLanes(a: untyped; p: int) =
  ## the elements of the array a with their lanes l and l xor p swapped, for
  ## p a power of 2 below the lanes of an element, or 0
  when typeof(a[0]) isnot SomeNumber:
    if p != 0:
      for i in 0..<a.len:
        let t = a[i]
        perm(a[i], p, t)

template hop(acc, u, o, v, st: untyped; e: untyped; nl: static int; r64: static bool = false; fm: static bool = false) =
  ## acc += U v, U as for load
  var m {.noInit.}: array[18, typeof(acc[0])]
  load(m, u, o, st, e, nl, r64, fm)
  hopm(acc, m, v, 0, hopFma)

template hopA(acc, u, o, v, st: untyped; e: untyped; nl: static int; r64: static bool = false; fm: static bool = false) =
  ## acc -= U^+ v, U as for load.  hop and hopA stay templates: as procs, clang
  ## merged the local and halo branches of the forward-only dslash into one
  ## block with the loads of all hops (MI300X: 368-418 VGPRs instead of 96)
  var m {.noInit.}: array[18, typeof(acc[0])]
  load(m, u, o, st, e, nl, r64, fm)
  hopAm(acc, m, v, 0, hopFma)

proc fetchL[T](v: var array[6,T]; x: ptr UncheckedArray[T]; o: int; V: static int) {.gpuInline, instShell.} =
  ## v = the 6 reals of a local site, x at o + c V
  forStatic c, 0, 5: v[c] = x[o + c*V]

proc fetchR[T](v: var array[6,T]; rb: ptr UncheckedArray[T]; o, sk, c0: int) {.gpuInline, instShell.} =
  ## v = reals c0.. of a receive position of rb, at o + c sk
  forStatic c, 0, 5: v[c] = rb[o + (c0+c)*sk]

template dots(i, d, y, yo, st, rs, ne, fx, xa, xs, xst, xw: untyped; normD: static bool; F: typedesc) =
  ## y.y and d.y of even site i, y at y[yo + c*st], in the element type F of
  ## doubles: with fx at rs[i] and rs[ne + i], else added lane by lane to
  ## sums 0 and 1 of the SumX xa of xs slots
  var yy = gpuTo(F, 0)
  var dy = gpuTo(F, 0)
  forStatic c, 0, 5:
    let yc = gpuTo(F, y[yo + c*st])
    when normD: yy += gpuTo(F, d[c])*gpuTo(F, d[c])
    else: yy += yc*yc
    dy += gpuTo(F, d[c])*yc
  if fx:
    rs[i] = yy
    rs[ne + i] = dy
  else:
    when F is SomeNumber:
      let k = 1 + (i and (xs-1))
      sumXAdd(xa, k, xst, xw, yy)
      sumXAdd(xa, k + xs, xst, xw, dy)
    else:
      for l in 0..<numNumbers(F):
        let k = 1 + ((i*numNumbers(F) + l) and (xs-1))
        sumXAdd(xa, k, xst, xw, yy[l])
        sumXAdd(xa, k + xs, xst, xw, dy[l])

proc dslash[V: static int; T](s: StagGpu[V,T]; q: int; d, x, y, rb: ptr UncheckedArray[T];
                              a, b: T; rs: ptr UncheckedArray[float]; dot, send: static bool;
                              j0 = 0; m = -1; nowait: static bool = false; normD: static bool = false) =
  ## d = a y + b D x on the sites of parity q, the remote sites of x from rb,
  ## laid out as the receive buffer of s.ex[1-q]; for q = 0 on the sites
  ## s.ord[j0 ..< j0+m], all by default.  With send, stores d in the send
  ## slots of s.ex[q]; with dot, y.y and d.y of each site as dots: in rs
  ## with s.fixed, else added to s.sx.
  ## With nowait, returns before the kernel completes; gpuWaitAsync waits
  ## for it.
  ## A kernel index stands for W lanes (backend/accel): one on a device.  On
  ## the CPU the forward links of 18 and 14 reals run on SIMD vectors, with
  ## the tables of the outer sites and a pack of d in place of the stores of
  ## send; links of 12 reals, whose sign differs between the lanes of a
  ## neighbor table, and both link caches run lane by lane.
  ## One thread calls, outside threads blocks: in one, onGpu gives the
  ## calling thread its share of the team's work.
  if numThreads > 1: qexError "StagGpu: dslash called inside a threads block"
  let fx = s.fixed
  let xa = s.sx.a
  let xs = s.sx.s
  let xst = s.sx.st
  let xw = s.sx.w
  let nk = if m >= 0: m elif q == 0: s.ne else: s.n - s.ne
  countHop(T, nk, 1)
  when dot:
    if not fx: s.sx.terms(nk)
  let nr = s.ex[1-q].nrecv
  let ro = s.ex[1-q].rofs
  let rst = s.ex[1-q].rstr
  let sl = s.ex[q].sslot
  let sd = s.ex[q].sdst
  let st = s.ex[q].sstr
  let nsl = s.ex[q].nslot
  let dT = d
  template kern(nl: static int; fw, r64, fm: static bool) =
    block:
      const W = when nl != 12 and fw: gpuLanes(T, V) else: 1  # 12 reals: a sign per lane
      const VE = V div W  # elements per real of an outer site
      type E = gpuElem(T, W)
      type F {.used.} = gpuElem(float, W)
      let n = s.n div W
      let ne {.used.} = s.ne div W
      let i0 = if q == 0: 0 else: s.ne div W
      let j1 {.used.} = j0 div W
      let od = when W == 1: s.ord else: s.ordo
      let nb = when W == 1: s.nbr else: s.nbo
      let lf = cast[ptr UncheckedArray[E]](s.lf)
      let lb {.used.} = cast[ptr UncheckedArray[E]](s.lb)
      let lh {.used.} = cast[ptr UncheckedArray[E]](s.lh[q])
      let d = cast[ptr UncheckedArray[E]](d)
      let x = cast[ptr UncheckedArray[E]](x)
      let y = cast[ptr UncheckedArray[E]](y)
      let rb = cast[ptr UncheckedArray[E]](rb)
      let rs {.used.} = cast[ptr UncheckedArray[F]](rs)
      template launch(body: untyped) =
        when nowait: onGpuQueue(nk div W, body)
        else: onGpu(nk div W, body)
      launch:
        template fetch(v, j: untyped) =
          if j < n:
            let o = vo(VE, j)
            forStatic c, 0, 5: v[c] = x[o + c*VE]
          else:
            when backendIsCpu:  # the halo in the layout of a field
              let o = vo(VE, j-n)
              forStatic c, 0, 5: v[c] = rb[o + c*VE]
            else:
              recvSite(ro, rst, rb, j-n, v)
        for i in gpuRange(nk div W):
          when W == 1:
            let k = if q == 0: int od[j0 + i] else: i0 + i
          else:
            let k = if q == 0: int(od[(j1 + i) div VE])*VE + (j1 + i) mod VE else: i0 + i
          let ko = uo(VE, k, nl)
          var acc {.noInit.}: array[6,E]
          forStatic c, 0, 5: acc[c] = gpuTo(E, 0)
          forStatic mu, 0, 3:
            forStatic fb, 0, 1:
              when W == 1:
                let jj = int nb[(4*fb+mu)*n + k]
                const pw = 0
              else:
                # outer site eo with the lanes swapped by pm: whole vectors
                # by pm div W, the lanes of a vector by pw
                let t = int nb[(4*fb+mu)*(n div VE) + k div VE]
                let pm = t mod V
                let pw = pm mod W
                let jj = (t div V)*VE + ((k mod VE) xor (pm div W))
              let j = if nl == 12 and jj < 0: -1-jj else: jj
              let e = if jj < 0: gpuTo(E, -1) else: gpuTo(E, 1)
              var v {.noInit.}: array[6,E]
              fetch(v, j)
              when fb == 0:
                swapLanes(v, pw)
                hop(acc, lf, nl*mu*n + ko, v, VE, e, nl, r64, fm)
              elif fw:
                if j < n:
                  # U and v are in the lanes of the neighbor: for this hop
                  # acc is too, 6 vectors to swap in place of the 24 of U, v
                  swapLanes(acc, pw)
                  hopA(acc, lf, nl*mu*n + uo(VE, j, nl), v, VE, e, nl, r64, fm)
                  swapLanes(acc, pw)
                else: hopA(acc, lh, lhAt(VE, j-n, nl), v, lhSt(VE, nr), e, nl, r64, fm)
              else: hopA(acc, lb, nl*mu*n + ko, v, VE, e, nl, r64, fm)
          let yo = vo(VE, k)
          if a == T(0):
            forStatic c, 0, 5: acc[c] = b*acc[c]
          else:
            forStatic c, 0, 5: acc[c] = fmadd(a, y[yo + c*VE], b*acc[c])  # see tailB
          forStatic c, 0, 5: d[yo + c*VE] = acc[c]
          when send and W == 1:
            sendSite(sl, sd, st, nsl, n, k, 0, acc)
          when dot:
            dots((when W == 1: j0 else: j1) + i, acc, y, yo, VE, rs, ne, fx, xa, xs, xst, xw, normD, F)
      when send and W > 1:
        if j0 == 0: s.ex[q].pack(dT)  # the sites with send slots come first
  template comp(r64, fm: static bool) =
    if s.nl == 12:
      if s.lb == nil: kern(12, true, r64, fm) else: kern(12, false, r64, fm)
    else:
      if s.lb == nil: kern(14, true, r64, fm) else: kern(14, false, r64, fm)
  if s.nl == 18:
    if s.lb == nil: kern(18, true, false, false) else: kern(18, false, false, false)
  else:
    when T is float32:
      if s.recon64: comp(true,false)
      elif s.reconFma: comp(false,true)
      else: comp(false,false)
    else: comp(false,false)

proc applyD2ee*[V: static int; T](s: StagGpu[V,T]; r, x, t: ptr UncheckedArray[T]; m2: float) =
  ## r_e = 4 m2 x_e - D_eo D_oe x_e, using t_o
  s.ex[0].pack(x)
  s.ex[0].start
  s.ex[0].wait
  s.dslash(1, t, x, x, s.ex[0].rbuf, T(0), T(1), nil, dot = false, send = true)
  s.ex[1].start
  s.ex[1].wait
  s.dslash(0, r, t, x, s.ex[1].rbuf, T(4*m2), T(-1), nil, dot = false, send = false)

proc applyD2eeCG[V: static int; T](s: StagGpu[V,T]; w, r, t: ptr UncheckedArray[T]; m2: float;
                                   classic: static bool = false): array[2,float] =
  ## w_e = 4 m2 r_e - D_eo D_oe r_e with the remote sites of r from s.rh,
  ## returning the global r_e.r_e and w_e.r_e: with s.fixed the site values
  ## summed in a fixed order by sumFixed, else the exact sums of s.sx.  Either
  ## way a solve repeats bit for bit.  Starts the
  ## exchange of the boundary of w in s.ex[0]; the caller waits for it.
  ## The first hop runs after the kernels already submitted, and the start
  ## of the exchange of t waits for them.
  ## With classic, read the completed ex[0] exchange and leave it idle;
  ## the first dot is w.w, used to estimate ||A|| without another reduction.
  tic("A r")
  let rb = when classic: s.ex[0].rbuf else: s.rh
  let rs = s.red
  s.dslash(1, t, r, r, rb, T(0), T(1), nil, dot = false, send = true, nowait = true)
  toc("dslash oe")
  s.ex[1].start
  toc("start oe")
  if s.split:
    s.dslash(0, w, t, r, nil, T(4*m2), T(-1), rs, dot = true, send = not classic, s.ne - s.nin, s.nin, nowait = true, normD = classic)
    toc("dslash eo local")
    s.ex[1].wait
    toc("wait oe")
    s.dslash(0, w, t, r, s.ex[1].rbuf, T(4*m2), T(-1), rs, dot = true, send = not classic, 0, s.ne - s.nin, normD = classic)
    gpuWaitAsync()
  else:
    s.ex[1].wait(sync = false)
    toc("wait oe")
    s.dslash(0, w, t, r, s.ex[1].rbuf, T(4*m2), T(-1), rs, dot = true, send = not classic, nowait = true, normD = classic)
  toc("dslash eo")
  when not classic: s.ex[0].start
  toc("start eo")
  if s.fixed:  # sumFixed waits for the hops
    sumFixed(result, rs, cast[ptr UncheckedArray[float]](addr s.red[2*s.ne]), s.hred, 2, s.ne)
  else: s.sx.read(result)
  toc("dots")
  getDefaultComm().allReduce(addr result[0], 2)
  when defined(stagWorkCount): inc stagWork.reductions
  toc("sum")

proc redot[V: static int; T](s: StagGpu[V,T]; x, y: ptr UncheckedArray[T]): float =
  ## local sum of x_e.y_e
  gpuSum(i, 6*s.ne, 1, [float(x[i])*float(y[i])])[0]

proc update[V: static int; T,U](s: StagGpu[V,T]; x: ptr UncheckedArray[U]; r, p, sv, w: ptr UncheckedArray[T]; a, b: T; ax: U) =
  ## p = r + b p, s = w + b s, x += a p, r -= a s on the even sites, and the
  ## same for the halo copies s.rh, s.sh from the w boundary received in
  ## s.ex[0], as two loops of one kernel over reals, on the CPU over SIMD
  ## vectors of them.  Two loops, not one loop branching on the index: CCE
  ## clang 21 (-O3, znver2) gave such a loop masked stores and let the store
  ## of one branch write in iterations of the other, below the arrays of the
  ## halo copies.  Returns before the kernel completes: the first hop of
  ## applyD2eeCG runs after it.  The halo copies
  ## repeat the owner's s and r bit for bit only when both round alike, hence
  ## fmadd in both branches: a compiler that contracts one and not the other
  ## lets the copies drift by a rounding per iteration, which breaks FP32 CGs
  ## on several ranks.
  if numThreads > 1: qexError "StagGpu: update called inside a threads block"  # as dslash
  const W = gpuLanes(T, V)
  type E = gpuElem(T, W)
  type EU {.used.} = gpuElem(U, W)
  let n6 = 6*s.ne div W
  let nh = 6*s.ex[0].nrecv div W
  let x = cast[ptr UncheckedArray[EU]](x)
  let r = cast[ptr UncheckedArray[E]](r)
  let p = cast[ptr UncheckedArray[E]](p)
  let sv = cast[ptr UncheckedArray[E]](sv)
  let w = cast[ptr UncheckedArray[E]](w)
  let wh = cast[ptr UncheckedArray[E]](s.ex[0].rbuf)
  let rh = cast[ptr UncheckedArray[E]](s.rh)
  let sh = cast[ptr UncheckedArray[E]](s.sh)
  onGpuQueue(n6):
    for t in gpuRange(n6):
      let pk = r[t] + b*p[t]
      let sk = fmadd(b, sv[t], w[t])
      p[t] = pk
      sv[t] = sk
      when U is T: x[t] += a*pk
      else: x[t] += ax*gpuTo(EU, pk)
      r[t] = fmadd(-a, sk, r[t])
    for t in gpuRange(nh):
      let sk = fmadd(b, sh[t], wh[t])
      sh[t] = sk
      rh[t] = fmadd(-a, sk, rh[t])

proc upload*[V: static int; T](s: StagGpu[V,T]; d: ptr UncheckedArray[T]; f: Field) =
  ## even sites of f, on the layout of the links, to d
  when f.V != V or numberType(f[0]) isnot T:
    {.error: "upload: the field and StagGpu differ in lanes or precision".}
  gpuMemCpyToGpu(d, addr f[0], 6*s.ne*sizeof(T))

proc download*[V: static int; T](s: StagGpu[V,T]; f: Field; d: ptr UncheckedArray[T]) =
  ## d to the even sites of f, on the layout of the links
  when f.V != V or numberType(f[0]) isnot T:
    {.error: "download: the field and StagGpu differ in lanes or precision".}
  gpuMemCpyToCpu(addr f[0], d, 6*s.ne*sizeof(T))

proc convert[V: static int; T,U](s: StagGpu[V,T]; d: ptr UncheckedArray[T]; x: ptr UncheckedArray[U]; ns = 1) =
  ## d_e = x_e in the precision of d, for ns systems one after the other
  let n = 6*ns*s.ne
  onGpu(n):
    for i in gpuRange(n): d[i] = T(x[i])

proc addTo[V: static int; T,U](s: StagGpu[V,T]; d: ptr UncheckedArray[T]; x: ptr UncheckedArray[U]) =
  ## d_e += x_e
  let n6 = 6*s.ne
  onGpu(n6):
    for i in gpuRange(n6): d[i] += T(x[i])

proc resid[V: static int; T](s: StagGpu[V,T]; r, b, a: ptr UncheckedArray[T]) =
  ## r_e = b_e - a_e
  let n6 = 6*s.ne
  onGpu(n6):
    for i in gpuRange(n6): r[i] = b[i] - a[i]

proc cg[V: static int; T,U](s: StagGpu[V,T]; x: ptr UncheckedArray[U]; b: ptr UncheckedArray[T]; m, r2stop: float;
                          maxits, verb: int; verify: static bool = true): tuple[its: int, r2: float] =
  ## Solves A x_e = b_e from x_e = 0 until the global |res|^2 <= r2stop or
  ## maxits iterations, with s.vec[0..4] as work vectors: rr = res, p, s,
  ## w = A rr, and t.  The iterations stop on the recursive rr, which drifts
  ## from b - A x.  With verify, rr = b - A x then decides, and while it
  ## misses r2stop and drops, with iterations left, the CG starts again from
  ## it with p = s = 0 and the same x.  Returns the iterations of all starts
  ## and |rr|^2, the true one with verify unless x = 0.
  let c = getDefaultComm()
  let rr = s.vec[0]
  let p = s.vec[1]
  let sv = s.vec[2]
  let w = s.vec[3]
  let t = s.vec[4]
  let n6 = 6*s.ne
  let nh = 6*s.ex[0].nrecv
  onGpu(n6):
    for i in gpuRange(n6):
      x[i] = U(0)
      rr[i] = b[i]
  let hb = s.ex[0].rbuf
  let rh = s.rh
  let sh = s.sh
  var itn = 0
  var r2, r2v = 0.0  # r2v: the true r2 of the last start
  while true:  # a start from rr: p = s = 0, the halo copies of rr and s
    countStart(T)
    onGpu(n6):
      for i in gpuRange(n6):
        p[i] = T(0)
        sv[i] = T(0)
    s.ex[0].pack(rr)
    s.ex[0].start
    s.ex[0].wait
    onGpu(nh):
      for k in gpuRange(nh):
        rh[k] = hb[k]
        sh[k] = T(0)
    var gd = s.applyD2eeCG(w, rr, t, m*m)
    if itn == 0: r2 = gd[0]  # else the true r2 above r2stop measured below
    var alpha, rp = 0.0
    var k = 0  # iterations of this start
    while itn < maxits and r2 > r2stop:
      tic("cg loop")
      let beta = if k == 0: 0.0 else: gd[0]/rp
      let den = if k == 0: gd[1] else: gd[1] - beta*gd[0]/alpha
      if den <= 0.0: break
      alpha = gd[0]/den
      rp = gd[0]
      s.ex[0].wait(sync = false)
      toc("wait w")
      s.update(x, rr, p, sv, w, T(alpha), T(beta), U(alpha))
      toc("update")
      gd = s.applyD2eeCG(w, rr, t, m*m)
      toc("Ar")
      r2 = gd[0]
      inc itn
      inc k
      if verb > 1:
        echo "GPU CG iteration: ", itn, "  r2: ", r2
      if verb > 2:
        var rr2 = s.redot(rr, rr)
        var wr = s.redot(w, rr)
        c.allReduce(rr2)
        when defined(stagWorkCount): inc stagWork.reductions
        c.allReduce(wr)
        when defined(stagWorkCount): inc stagWork.reductions
        echo "  r.r: ", gd[0], " ", rr2, "  w.r: ", gd[1], " ", wr
    s.ex[0].wait
    when not verify: break
    else:
      if itn == 0: break  # x = 0, rr = b
      s.applyD2ee(w, x, t, m*m)
      s.resid(rr, b, w)
      r2 = s.redot(rr, rr)
      c.allReduce(r2)
      when defined(stagWorkCount): inc stagWork.reductions
      if verb > 1:
        echo "GPU CG iteration: ", itn, "  true r2: ", r2
      if r2 <= r2stop or itn >= maxits or r2v > 0.0 and r2 >= r2v: break
      r2v = r2
  (itn, r2)

proc addSolve(sp: var SolverParams; its: int; r2: float) =
  ## One solve, with its true relative squared residual, as the CPU solvers record.
  inc sp.calls
  sp.iterations += its
  sp.iterationsMax = max(sp.iterationsMax, its)
  sp.r2.push r2

proc solveEE*[V: static int; T](s: StagGpu[V,T]; r, x: Field; m: float; sp: var SolverParams) =
  ## Solves A r_e = x_e by CG from r_e = 0, as solveEE, until the true
  ## |x_e - A r_e|^2 <= sp.r2req |x_e|^2.  It stops short of that at
  ## sp.maxits iterations, or when a restart from the true residual no
  ## longer reduces it, at its rounding floor; r_e is then the solution of
  ## that last restart, whose residual sp records.
  tic("solveEE")
  let c = getDefaultComm()
  let b = s.vec[5]
  let xx = s.vec[6]
  s.upload(b, x)
  var b2 = s.redot(b, b)
  c.allReduce(b2)
  when defined(stagWorkCount): inc stagWork.reductions
  toc("setup")
  let t0 = epochTime()
  let (itn, r2) = when T is float64:
    block:
      let z = s.refineEE(nil, xx, b, m, sp.r2req*b2, 0.0, sp.maxits, sp.verbosity)
      (z.its,z.r2)
  else: s.cg(xx, b, m, sp.r2req*b2, sp.maxits, sp.verbosity)
  let secs = epochTime() - t0
  toc("cg")
  s.download(r, xx)
  sp.addSolve(itn, if b2 > 0: r2/b2 else: 0.0)
  sp.seconds += secs
  let flops = float((2*8*72 + 60)*s.ne*itn)  # per even site: 2 hops of 8 links, 72 flops each, 60 for the vectors
  sp.flops += flops
  if sp.verbosity > 0:
    let gf = 1e-9*flops*float(c.size)/secs
    echo "GPU CG iterations: ", itn, "  r2/b2: ", (if b2 > 0: r2/b2 else: 0.0), "  secs: ", secs, "  Gflops: ", gf
  toc("end")

proc targetS(r2, stop, r2in: float): float =
  ## The requested squared residual, bounded by the precision of the inner solve.
  max(stop, max(r2in, float(epsilon(float32)))*r2)

proc refineEE[V: static int](s: StagGpu[V,float64]; ss: ptr StagGpu[V,float32]; x, b: ptr UncheckedArray[float64];
                             m, stop, r2in: float; maxits, verb: int): tuple[its,nres,nupd: int,r2: float] =
  ## Only accept corrections that reduce ||b-Ax||. The inner solver owns
  ## vec[0..4]; its immutable source and trial solution live in vec[7..8].
  let rd = s.vec[7]
  let y = s.vec[8]
  let ad = s.vec[3]
  let t = s.vec[4]
  var inner = ss
  let n6 = 6*s.ne
  onGpu(n6):
    for i in gpuRange(n6):
      x[i] = 0.0
      rd[i] = b[i]
  var r2 = s.redot(rd,rd)
  getDefaultComm().allReduce(r2)
  when defined(stagWorkCount): inc stagWork.reductions
  while result.its < maxits and r2 > stop:
    let z = s.solveA(y,rd,m,stop,maxits-result.its,inner,r2in,verb)
    result.its += z.its
    result.nupd += z.nres
    onGpu(n6):
      for i in gpuRange(n6): y[i] += x[i]
    s.applyD2ee(ad,y,t,m*m)
    s.resid(rd,b,ad)
    var next = s.redot(rd,rd)
    getDefaultComm().allReduce(next)
    when defined(stagWorkCount): inc stagWork.reductions
    inc result.nres
    if next < r2 or next <= stop:
      s.convert(x,y)
      r2 = next
    else:
      if inner == nil: break
      inner = nil
      if verb > 0: echo "GPU CG: mixed correction stalled; retrying in FP64"
      s.applyD2ee(ad,x,t,m*m)
      s.resid(rd,b,ad)
    if verb > 1:
      echo "GPU mixed CG iterations: ", result.its, "  true r2: ", r2
  result.r2 = r2

proc solveEE*[V: static int](s: StagGpu[V,float64]; ss: StagGpu[V,float32]; r, x: Field; m: float;
                             sp: var SolverParams; r2in = 1e-6) =
  ## As solveEE, with the CG iterations in single precision: each restart
  ## solves A e = res in ss bounded by targetS, then r += e and res = x - A r
  ## in double, until the request, sp.maxits iterations, or a restart that
  ## no longer reduces |res|^2.  s and ss must hold the same current links.
  tic("solveEE mixed")
  let c = getDefaultComm()
  let b = s.vec[5]
  let xd = s.vec[6]
  s.upload(b, x)
  var b2 = s.redot(b, b)
  c.allReduce(b2)
  when defined(stagWorkCount): inc stagWork.reductions
  toc("setup")
  let t0 = epochTime()
  let (itn, nres, nupd, r2) = s.refineEE(unsafeAddr ss, xd, b, m, sp.r2req*b2, r2in, sp.maxits, sp.verbosity)
  let secs = epochTime() - t0
  toc("cg")
  s.download(r, xd)
  sp.addSolve(itn, if b2 > 0: r2/b2 else: 0.0)
  sp.reliable += nupd
  sp.seconds += secs
  let flops = float((2*8*72 + 60)*s.ne*(itn+nres+nupd))
  sp.flops += flops
  if sp.verbosity > 0:
    let gf = 1e-9*flops*float(c.size)/secs
    echo "GPU mixed CG iterations: ", itn, "  restarts: ", nres, "  updates: ", nupd, "  r2/b2: ", (if b2 > 0: r2/b2 else: 0.0),
      "  secs: ", secs, "  Gflops: ", gf
  toc("end")

# HMC with the links of a GpuGauge: s keeps 18 reals per link and both sets

proc stagSigns*[V: static int; E](g: openArray[Field[V,E]]): ptr UncheckedArray[float] =
  ## [8][n] on the device: the sign of U_mu(x), then of U_mu(x-mu), for g a
  ## unit gauge field after setBC and stagPhase
  let lo = g[0].l
  let nd = lo.nDim
  let no = lo.nSitesOuter
  let n = V*no
  let c = getDefaultComm()
  var w = newSeq[int](nd)
  for d in 0..<nd: w[d] = 1
  let hl = lo.makeHaloLayout(w, w)
  var off = newSeq[int32](nd)
  var sg = newSeq[float](2*nd*n)
  type U = eval(index(E, type(asSimd(0))))
  var u {.noInit.}: U
  for mu in 0..<nd:
    off[mu] = -1
    let hm = hl.makeHaloMap(c, @[off])
    off[mu] = 0
    let h = makeHalo(hl, g[mu])
    h.update(hm, c)
    for o in 0..<no:
      let e = hl.neighborBck[mu][o]
      for l in 0..<V:
        u := g[mu]{V*o+l}
        sg[mu*n + V*o+l] = float(u[0,0].re)
        u := h[e][asSimd(l)]
        sg[(nd+mu)*n + V*o+l] = float(u[0,0].re)
  sg.toDevice

proc setLinks*[V: static int; T](s: StagGpu[V,T]; g: var GpuGauge[V]; sg: ptr UncheckedArray[float]) =
  ## The links of s from those of g times the signs sg of stagSigns.  For
  ## links of 12 reals the signs in s.nbr are those of a unit gauge field
  ## with the phases, as newStagGpu gives, so the links of g must be SU(3).
  let n = g.n
  let b = g.box
  let h = g.halos
  let u = g.u  # the local links from the array itself: nvcc loads through a view's address as from any memory
  let nl = s.nl
  let ne = s.ne
  let fn = s.nbr
  let lf = s.lf
  let lb = s.lb
  let lh0 = s.lh[0]
  let lh1 = s.lh[1]
  let nr0 = s.ex[1].nrecv
  let nr1 = s.ex[0].nrecv
  let nbo {.used.} = s.nbo
  let no {.used.} = n div V
  template put(d, o, st, m, sc, nl: untyped) =
    ## sc m to d[o + e*st], e < nl, for sc = +-1; nl of the kernel
    if nl == 14:
      forStatic e, 0, 11: d[o + e*st] = T(sc*m[e])
      mdet(dr, di, m)
      d[o + 12*st] = T(sc*dr)
      d[o + 13*st] = T(sc*di)
    else:
      for e in 0..<nl: d[o + e*st] = T(sc*m[e])
  const L = siteLanes(V)
  forLinks(g, mu, si):
    let sj = b.nbrBck(mu, si)  # x-mu
    let hh = cast[ptr UncheckedArray[float]](h[mu].h)  # lane k >= n of the box at lo18(V, k-n)
    for l in 0..<L:  # the lanes of si and of sj
      let k = L*si[] + l
      let kb = L*sj[] + l
      let ol = nl*mu*n + uo(V, k, nl)
      var x {.noInit.}: array[18, float]
      mload(x, u, 18*mu*n + lo18(V, k), V)
      let sf = sg[mu*n + k]
      put(lf, ol, V, x, sf, nl)
      if kb < n: mload(x, u, 18*mu*n + lo18(V, kb), V)
      else: mload(x, hh, lo18(V, kb - n), V)
      let sb = sg[(4+mu)*n + k]
      if lb != nil:
        put(lb, ol, V, x, sb, nl)
      else:
        when backendIsCpu:  # every lane of a halo site, as newStagGpu
          let eo = int(nbo[(4+mu)*no + k div V]) div V
          let j = if eo >= no: V*eo + k mod V else: 0
        else:
          let jj = int fn[(4+mu)*n + k]
          let j = if jj < 0 and nl == 12: -1-jj else: jj
        if j >= n:
          if k < ne: put(lh0, lhAt(V, j-n, nl), lhSt(V, nr0), x, sb, nl)
          else: put(lh1, lhAt(V, j-n, nl), lhSt(V, nr1), x, sb, nl)

proc norm2*[V: static int; T](s: StagGpu[V,T]; x: ptr UncheckedArray[T]): float =
  ## global |x|^2 over all sites
  result = gpuSum(i, 6*s.n, 1, [float(x[i])*float(x[i])])[0]
  getDefaultComm().allReduce(result)
  when defined(stagWorkCount): inc stagWork.reductions

proc applyM*[V: static int; T](s: StagGpu[V,T]; d, x: ptr UncheckedArray[T]; m: float) =
  ## d_e = m x_e + D_eo x_o/2, the even sites of stag.D(d, x, m)
  getDefaultComm().barrier
  s.ex[1].pack(x)
  s.ex[1].start
  s.ex[1].wait
  s.dslash(0, d, x, x, s.ex[1].rbuf, T(m), T(0.5), nil, dot = false, send = false)

proc applyMfull*[V: static int; T](s: StagGpu[V,T]; d, x: ptr UncheckedArray[T]; m: float; mo = m) =
  ## d = (m + D/2) x on all sites, as stag.D; with mo, mo x_o for m x_o on
  ## the odd sites
  let c = getDefaultComm()
  c.barrier
  s.ex[1].pack(x)
  s.ex[1].start
  s.ex[1].wait
  s.dslash(0, d, x, x, s.ex[1].rbuf, T(m), T(0.5), nil, dot = false, send = false)
  c.barrier
  s.ex[0].pack(x)
  s.ex[0].start
  s.ex[0].wait
  s.dslash(1, d, x, x, s.ex[0].rbuf, T(mo), T(0.5), nil, dot = false, send = false)

# solveM solves M x = (m + D/2) x = b through the even system,
#   A x_e = q = 4m b_e - 2 D_eo b_o,  x_o = b_o/m - D_oe x_e/(2m)
#   (b - M x)_e = (q - A x_e)/(4m),  (b - M x)_o = 0 in exact arithmetic,
# so |b - M x|^2 <= r2req |b|^2 asks |q - A x_e|^2 <= 16m^2 r2req |b|^2;
# the CG stops there as stag.solve does, see targetA, and correctM checks
# b - M x.  The true |q - A x_e| can't drop below about eps |A| |x_e|,
# which for small m and r2req can exceed the target: rounding x_e by d
# changes x_o by D_oe d/(2m) and b - M x by A d/(4m).  A correction y from
# b - M x, added to x_e and x_o, is small, so its rounding is too.
#
# m = 0: the equations above divide by m.  stag.solve takes solveReconR
# there, and stagForceSolve of hmcAction the even solve alone, without a
# division:
#   A y_e = 4 b_e,  x = M^+ y:  x_e = m y_e = 0,  x_o = -D_oe y_e/2   (b_o = 0)
# solveM does the same for b_o = 0 and keeps y_e, the psi_e of
# stagForceSolve, in x_e.  (y_e, x_o) is the x above with 1 for the m of q
# and of x_o (oddMass), which solves M with the mass 1 on the odd rows,
#   D_eo x_o/2 = b_e,  x_o + D_oe x_e/2 = 0,
# through the same A.  The residual correctM checks is that of this system:
# b_e - A y_e/4 on the even sites, as solveEE.  An odd source at m = 0 needs
# the odd system: evenSource stops there.

proc oddMass*(m: float): float =
  ## the m of q and x_o in solveM: m, and 1 for m = 0, where x_e holds
  ## 4 A^-1 b_e, the limit of x_e/m
  if m == 0.0: 1.0 else: m

proc evenSource(m, b2o: float) =
  ## M^-1 b of an odd source at m = 0 comes from the odd system, which
  ## solveM does not solve
  if m == 0.0 and b2o != 0.0: qexError "solveM: m = 0 takes a source on the even sites"

proc norm2EO[V: static int](s: StagGpu[V,float]; b: ptr UncheckedArray[float]; full: bool): array[2, float] =
  ## global |b_e|^2 and |b_o|^2, b_o = 0 unless full
  let ne6 = 6*s.ne
  result = gpuSum(i, (if full: 6*s.n else: ne6), 2):
    let t = b[i]*b[i]
    if i < ne6: [t, 0.0] else: [0.0, t]
  getDefaultComm().allReduce(addr result[0], 2)
  when defined(stagWorkCount): inc stagWork.reductions

proc targetA(m, stop, b2o: float): float =
  ## the CG target of |q - A x_e|^2 for |b - M x|^2 <= stop, as the CPU
  ## solveInner: 16m^2 (stop - |b_o|^2) for |b_o|^2 <= stop/2, as
  ## solveReconR and solveEE, else 0.99 16m^2 stop, as solveReconL, whose
  ## margin covers the rounding of x_o; m as in q, oddMass
  let c = oddMass(m)
  16.0*c*c*(if b2o <= 0.5*stop: stop - b2o else: 0.99*stop)

proc rhs[V: static int](s: StagGpu[V,float]; q, b: ptr UncheckedArray[float]; m: float; full: bool) =
  ## q_e = 4m b_e - 2 D_eo b_o, b_o = 0 unless full
  let c = oddMass(m)
  if full:
    getDefaultComm().barrier
    s.ex[1].pack(b)
    s.ex[1].start
    s.ex[1].wait
    s.dslash(0, q, b, b, s.ex[1].rbuf, 4.0*c, -2.0, nil, dot = false, send = false)
  else:
    let n6 = 6*s.ne
    onGpu(n6):
      for i in gpuRange(n6): q[i] = 4.0*c*b[i]

proc reconO[V: static int](s: StagGpu[V,float]; x, b: ptr UncheckedArray[float]; m: float; full: bool) =
  ## x_o = b_o/m - D_oe x_e/(2m), b_o = 0 unless full
  let c = oddMass(m)
  getDefaultComm().barrier
  s.ex[0].pack(x)
  s.ex[0].start
  s.ex[0].wait
  if full: s.dslash(1, x, x, b, s.ex[0].rbuf, 1.0/c, -0.5/c, nil, dot = false, send = false)
  else: s.dslash(1, x, x, x, s.ex[0].rbuf, 0.0, -0.5/c, nil, dot = false, send = false)

proc solveA[V: static int](s: StagGpu[V,float]; x, q: ptr UncheckedArray[float]; m, r2stop: float; maxits: int;
                           ss: ptr StagGpu[V,float32]; r2in: float; verb: int): tuple[its,nres: int] =
  ## A x_e = q_e from x_e = 0 until |q - A x|^2 <= r2stop, recursive in
  ## the inner precision, bounded by its epsilon with ss, or maxits
  ## iterations.  correctM refines the full solution from b - M x.
  if ss == nil: result.its = s.cg(x, q, m, r2stop, maxits, verb, verify = false).its
  else:
    let rs = ss.vec[5]
    let e = ss.vec[6]
    var q2 = s.redot(q, q)
    getDefaultComm().allReduce(q2)
    when defined(stagWorkCount): inc stagWork.reductions
    if ss[].ctrl.kind == 1:
      var xx,bb: array[nBatch,ptr UncheckedArray[float64]]
      var mm,rq: array[nBatch,float]
      var mi: array[nBatch,int]
      xx[0] = x
      bb[0] = q
      mm[0] = m
      rq[0] = max(r2stop,r2in*q2)
      mi[0] = maxits
      let z = cgR(s,ss[],xx,bb,mm,rq,mi,1,verb,false)
      result = (z.its[0],z.nres[0])
    else:
      ss[].convert(rs, q)
      if ss[].ctrl.kind == 2 and ss[].ctrl.acc64:
        result.its = ss[].cg(x,rs,m,targetS(q2,r2stop,r2in),maxits,verb,verify=false).its
      else:
        result.its = ss[].cg(e, rs, m, targetS(q2, r2stop, r2in), maxits, verb, verify = false).its
        s.convert(x, e)

proc correctM[V: static int](s: StagGpu[V,float]; x, b: ptr UncheckedArray[float]; m: float; full: bool;
                             stop: float; its: var int; maxits: int; ss: ptr StagGpu[V,float32];
                             r2in: float; verb: int; nr: var int): float =
  ## Refine the accepted x. q, trial y and the full residual use vec[5..7],
  ## disjoint from the inner CG workspace, including an FP64 retry.
  let q = s.vec[5]
  let y = s.vec[6]
  let r = s.vec[7]
  let ne6 = 6*s.ne
  let n6 = 6*s.n
  var inner = ss
  let mo = oddMass(m)
  s.applyMfull(r,x,m,mo)
  onGpu(n6):
    for i in gpuRange(n6): r[i] = (if full or i<ne6: b[i] else: 0.0)-r[i]
  var rr = s.norm2EO(r,true)
  result = rr[0]+rr[1]
  while result > stop and its < maxits:
    s.rhs(q,r,m,true)
    let z = s.solveA(y,q,m,targetA(m,stop,rr[1]),maxits-its,inner,r2in,verb)
    its += z.its
    nr += z.nres
    s.reconO(y,r,m,true)
    onGpu(n6):
      for i in gpuRange(n6): y[i] += x[i]
    s.applyMfull(r,y,m,mo)
    onGpu(n6):
      for i in gpuRange(n6): r[i] = (if full or i<ne6: b[i] else: 0.0)-r[i]
    let next = s.norm2EO(r,true)
    let val = next[0]+next[1]
    if val < result or val <= stop:
      onGpu(n6):
        for i in gpuRange(n6): x[i] = y[i]
      result = val
      rr = next
    else:
      if inner == nil: break
      inner = nil
      if verb > 0: echo "GPU solveM: mixed correction stalled; retrying in FP64"
      s.applyMfull(r,x,m,mo)
      onGpu(n6):
        for i in gpuRange(n6): r[i] = (if full or i<ne6: b[i] else: 0.0)-r[i]
    if verb > 1:
      echo "GPU solveM iterations: ", its, "  |b - M x|^2: ", result, "  requested: ", stop

proc solveM*[V: static int](s: StagGpu[V,float]; x, b: ptr UncheckedArray[float]; m: float;
                            sp: var SolverParams; ss: ptr StagGpu[V,float32] = nil; r2in = 1e-6;
                            full = false) =
  ## M x = b from x = 0, with the true full residual deciding convergence.
  ## A failed mixed correction retries in FP64 within the same budget.
  let t0 = epochTime()
  let b2 = s.norm2EO(b,full)
  evenSource(m, b2[1])
  let bb = b2[0]+b2[1]
  let n6 = 6*s.n
  onGpu(n6):
    for i in gpuRange(n6): x[i] = 0.0
  var its,nr = 0
  let r2 = s.correctM(x,b,m,full,sp.r2req*bb,its,sp.maxits,ss,r2in,sp.verbosity,nr)
  sp.addSolve(its,if bb>0: r2/bb else: 0.0)
  sp.reliable += nr
  sp.seconds += epochTime() - t0
  sp.flops += float((2*8*72 + 60)*s.ne*its)  # as solveEE

proc outerM*[V: static int](s: StagGpu[V,float]; f, x: ptr UncheckedArray[float]; t: float) =
  ## f_mu(y) += t x(y) x(y+mu)^+ over all sites, f like GpuGauge.u: the one
  ## link force before the phases and the smearing pullback, as fforce of
  ## staghmc_sh accumulates it over the mass terms
  getDefaultComm().barrier
  for q in 0..1:
    s.ex[q].pack(x)
    s.ex[q].start
  for q in 0..1: s.ex[q].wait
  let n = s.n
  let ne = s.ne
  let nl = s.nl
  let nb = s.nbr
  let ro0 = s.ex[0].rofs
  let rs0 = s.ex[0].rstr
  let rb0 = s.ex[0].rbuf
  let ro1 = s.ex[1].rofs
  let rs1 = s.ex[1].rstr
  let rb1 = s.ex[1].rbuf
  onGpu(4*n):
    for i in gpuRange(4*n):
      let mu = i div n
      let k = i - mu*n
      let jj = int nb[mu*n + k]
      let j = if nl == 12 and jj < 0: -1-jj else: jj
      var v {.noInit.}: array[6, float]
      if j < n:
        let o = vo(V, j)
        forStatic c, 0, 5: v[c] = x[o + c*V]
      elif k < ne: recvSite(ro1, rs1, rb1, j-n, v)
      else: recvSite(ro0, rs0, rb0, j-n, v)
      let yo = vo(V, k)
      let o = 18*mu*n + lo18(V, k)
      forStatic a, 0, 2:
        forStatic b, 0, 2:
          f[o + (6*a+2*b)*V] += t*(x[yo + 2*a*V]*v[2*b] + x[yo + (2*a+1)*V]*v[2*b+1])
          f[o + (6*a+2*b+1)*V] += t*(x[yo + (2*a+1)*V]*v[2*b] - x[yo + 2*a*V]*v[2*b+1])

proc forceM*[V: static int](s: StagGpu[V,float]; g: GpuGauge[V]; sg: ptr UncheckedArray[float];
                            p, x: ptr UncheckedArray[float]; t: float) =
  ## p_mu(y) -= t e(y) TAH(x(y) (U_mu(y) x(y+mu))^+) with the links of g
  ## times the signs sg of stagSigns, e = 1 on even and -1 on odd sites,
  ## as oneLinkForce of staghmc
  getDefaultComm().barrier
  for q in 0..1:
    s.ex[q].pack(x)
    s.ex[q].start
  for q in 0..1: s.ex[q].wait
  let n = s.n
  let ne = s.ne
  let u = g.u
  let nl = s.nl
  let nb = s.nbr
  let ro0 = s.ex[0].rofs
  let rs0 = s.ex[0].rstr
  let rb0 = s.ex[0].rbuf
  let ro1 = s.ex[1].rofs
  let rs1 = s.ex[1].rstr
  let rb1 = s.ex[1].rbuf
  onGpu(4*n):
    for i in gpuRange(4*n):
      let mu = i div n
      let k = i - mu*n
      let jj = int nb[mu*n + k]
      let j = if nl == 12 and jj < 0: -1-jj else: jj
      var v {.noInit.}: array[6, float]
      if j < n:
        let o = vo(V, j)
        forStatic c, 0, 5: v[c] = x[o + c*V]
      elif k < ne: recvSite(ro1, rs1, rb1, j-n, v)
      else: recvSite(ro0, rs0, rb0, j-n, v)
      let o = 18*mu*n + lo18(V, k)
      var m {.noInit.}: array[18, float]
      mload(m, u, o, V)
      var w {.noInit.}: array[6, float]  # U_mu(y) x(y+mu)
      forStatic c, 0, 5: w[c] = 0.0
      hopm(w, m, v, 0, hopFma)
      let yo = vo(V, k)
      var y {.noInit.}: array[6, float]
      forStatic c, 0, 5: y[c] = x[yo + c*V]
      var f {.noInit.}, g {.noInit.}: array[18, float]  # f_ab = y_a conj(w_b)
      forStatic a, 0, 2:
        forStatic b, 0, 2:
          f[6*a+2*b] = y[2*a]*w[2*b] + y[2*a+1]*w[2*b+1]
          f[6*a+2*b+1] = y[2*a+1]*w[2*b] - y[2*a]*w[2*b+1]
      mtah(g, f)
      let sc = sg[mu*n + k]*(if k < ne: t else: -t)  # sign of stagSigns times t e(y)
      forStatic e, 0, 17: p[o + e*V] -= sc*g[e]

# Several systems at once, up to nBatch per hop.  The vectors of the
# right-hand sides stay in their own arrays, 6n reals each as above, but
# one hop kernel loads each link once for the C systems still iterating
# and one exchange carries them: slot j of the nBatch slots in the
# components 6j..6j+5 of an exchange of 6 nBatch reals per site.  The
# kernels come in widths C = 1..nBatch, so a slot without a system costs
# nothing.  The slots take the systems sorted by mass, lightest first, a
# slot the next one when its system stops, so the hops load the links as
# often as the busiest slot iterates: max(n_1, n_3 + n_4) times for four
# systems of n_1 >= n_2 >= n_3 >= n_4 iterations in three slots.  Needs
# newStagGpu(batch = true).

proc sysB[T](a: ptr UncheckedArray[T]; n6: int): array[nBatch, ptr UncheckedArray[T]] =
  ## nBatch vectors of n6 reals in one allocation
  for j in 0..<nBatch: result[j] = cast[ptr UncheckedArray[T]](addr a[j*n6])

# The kernels capture an array of the systems as the variables a0, a1,
# ..., which both backends pass by value, the OpenMP one only as scalars.

macro unpackB(a: typed; n: static int): untyped =
  ## let a0 = a[0], a1 = a[1], ..., a(n-1) = a[n-1]
  result = newStmtList()
  for j in 0..<n:
    result.add newLetStmt(ident($a & $j), newTree(nnkBracketExpr, a, newLit(j)))

macro pickS(a: untyped; j: static int): untyped =
  ## aj of unpackB(a, n) for a static j
  ident($a & $j)

macro pickB(a, j: untyped; n: static int): untyped =
  ## aj of unpackB(a, n)
  result = nnkCaseStmt.newTree(j)
  for k in 0..<n-1:
    result.add nnkOfBranch.newTree(newLit(k), ident($a & $k))
  result.add nnkElse.newTree(ident($a & $(n-1)))

template forActive(act: int; body: untyped) =
  ## body for the systems in act with C, their number, and so: array[C, int]
  ## their slots, C static
  var cnt = 0
  for j in 0..<nBatch:
    if (act and (1 shl j)) != 0: inc cnt
  forStatic cw, 1, nBatch:
    if cnt == cw:
      const C {.inject.} = cw
      var so {.inject, noInit.}: array[C, int]
      var q = 0
      for j in 0..<nBatch:
        if (act and (1 shl j)) != 0:
          so[q] = j
          inc q
      body

template sel(C: static int; a, so: untyped): untyped =
  ## a[so[q]] for q in 0..<C
  var r {.noInit.}: array[C, typeof(a[0])]
  for q in 0..<C: r[q] = a[so[q]]
  r

proc tailB[N: static int; T; S](acc: var array[N,T]; j: static int; a, b: S; y, d: ptr UncheckedArray[T]; yo: int;
                                V: static int) {.gpuInline, instShell.} =
  ## acc_j = a y + b acc_j, stored in d, y and d at yo + c V; a and b numbers.
  ## fmadd fixes which product rounds: compilers fused one or the other,
  ## and their choice changed with the code around the kernel.  With b = -1
  ## in the CGs, fmadd(a, y, -acc) rounds once.
  if a == S(0):
    forStatic c, 0, 5: acc[6*j+c] = b*acc[6*j+c]
  else:
    forStatic c, 0, 5: acc[6*j+c] = fmadd(a, y[yo + c*V], b*acc[6*j+c])
  forStatic c, 0, 5: d[yo + c*V] = acc[6*j+c]

proc dotB[N: static int; T; F](acc: array[N,T]; j: static int; y: ptr UncheckedArray[T]; yo: int;
                               rs: ptr UncheckedArray[F]; sj, ne, p: int; fx: bool;
                               xa: ptr UncheckedArray[uint64]; xs, xst, xw: int; V: static int; normD: static bool) {.gpuInline, instShell.} =
  ## y.y (acc_j.acc_j with normD) and acc_j.y of even site p as the dots of
  ## slot sj, as dslashB, in the element type F of doubles
  var yy = gpuTo(F, 0)
  var dy = gpuTo(F, 0)
  forStatic c, 0, 5:
    let yc = gpuTo(F, y[yo + c*V])
    when normD: yy += gpuTo(F, acc[6*j+c])*gpuTo(F, acc[6*j+c])
    else: yy += yc*yc
    dy += gpuTo(F, acc[6*j+c])*yc
  if fx:
    rs[2*sj*ne + p] = yy
    rs[(2*sj+1)*ne + p] = dy
  else:
    when F is SomeNumber:
      let k = 1 + 2*sj*xs + (p and (xs-1))
      sumXAdd(xa, k, xst, xw, yy)
      sumXAdd(xa, k + xs, xst, xw, dy)
    else:
      for l in 0..<numNumbers(F):
        let k = 1 + 2*sj*xs + ((p*numNumbers(F) + l) and (xs-1))
        sumXAdd(xa, k, xst, xw, yy[l])
        sumXAdd(xa, k + xs, xst, xw, dy[l])

proc packB[C: static int; T](ex: GpuHaloEx[T]; f: array[C, ptr UncheckedArray[T]]; so: array[C, int]) =
  ## pack for C vectors of 6 reals per site, f_j into the components
  ## 6 so_j.. of an exchange of 6 nBatch reals per site
  let v = ex.v
  let ns = ex.nsend
  let si = ex.sidx
  let sd = ex.sdst
  let st = ex.sstr
  unpackB(f, C)
  unpackB(so, C)
  onGpuQueue(6*C*ns):
    for t in gpuRange(6*C*ns):
      let c = t div ns
      let k = t - c*ns
      let js = c div 6
      let cc = c - 6*js
      let j = int si[k]
      sd[k][(6*pickB(so, js, C) + cc)*int st[k]] = pickB(f, js, C)[((j div v)*6 + cc)*v + j mod v]

proc dslashB[V: static int; C: static int; T](s: StagGpu[V,T]; q: int; d, x, y: array[C, ptr UncheckedArray[T]];
                                              rb: ptr UncheckedArray[T]; a, b: array[C, T]; so: array[C, int];
                                              rs: ptr UncheckedArray[float]; dot, send: static bool;
                                              j0 = 0; m = -1; nowait: static bool = false; normD: static bool = false) =
  ## dslash for C systems, d_j = a_j y_j + b_j D x_j: system j of slot so_j
  ## reads the remote sites of x_j from the components 6 so_j.. of rb, laid
  ## out as the receive buffer of s.exB[1-q], sends as dslash with s.exB[q]
  ## to its components there, and stores y_j.y_j, d_j.y_j of even site p at
  ## rs[2 so_j ne + p] and rs[(2 so_j + 1) ne + p] with s.fixed, else adds
  ## them to the sums 2 so_j and 2 so_j + 1 of s.sxB.  On SIMD vectors with
  ## the CPU backend as dslash.
  let fx = s.fixed
  let xa = s.sxB.a
  let xs = s.sxB.s
  let xst = s.sxB.st
  let xw = s.sxB.w
  let nk = if m >= 0: m elif q == 0: s.ne else: s.n - s.ne
  countHop(T, nk, C)
  when dot:
    if not fx: s.sxB.terms(nk)
  let nr = s.ex[1-q].nrecv
  let ro = s.exB[1-q].rofs
  let rst = s.exB[1-q].rstr
  let sl = s.exB[q].sslot
  let sd = s.exB[q].sdst
  let st = s.exB[q].sstr
  let nsl = s.exB[q].nslot
  let dT = d
  unpackB(a, C)
  unpackB(b, C)
  unpackB(so, C)
  template kern(nl: static int; fw, r64, fm: static bool) =
    block:
      const W = when nl != 12 and fw: gpuLanes(T, V) else: 1  # as dslash
      const VE = V div W
      type E = gpuElem(T, W)
      type F {.used.} = gpuElem(float, W)
      let n = s.n div W
      let ne {.used.} = s.ne div W
      let i0 = if q == 0: 0 else: s.ne div W
      let j1 {.used.} = j0 div W
      let od = when W == 1: s.ord else: s.ordo
      let nb = when W == 1: s.nbr else: s.nbo
      let lf = cast[ptr UncheckedArray[E]](s.lf)
      let lb {.used.} = cast[ptr UncheckedArray[E]](s.lb)
      let lh {.used.} = cast[ptr UncheckedArray[E]](s.lh[q])
      let rb = cast[ptr UncheckedArray[E]](rb)
      let rs {.used.} = cast[ptr UncheckedArray[F]](rs)
      let xe {.inject.} = cast[array[C, ptr UncheckedArray[E]]](x)
      let ye {.inject.} = cast[array[C, ptr UncheckedArray[E]]](y)
      let de {.inject.} = cast[array[C, ptr UncheckedArray[E]]](d)
      unpackB(xe, C)
      unpackB(ye, C)
      unpackB(de, C)
      let nkw = nk div W
      template launch(body: untyped) =  # sub-groups of 16 on PVC
        when nowait: onGpuQueue(nkw, 16, body)
        else: onGpu(nkw, 16, body)
      launch:
        template fetch(v, j, xj, c0: untyped) =
          ## the branch stays at the call site: the receive offsets and buffer load in the halo
          ## branch, where a proc would take them over all hops (B200: dslashB 128 -> 156
          ## registers, 3-system CG 4.5% slower)
          if j < n: fetchL(v, xj, vo(VE, j), VE)
          else:
            when backendIsCpu:  # the halo in the layout of a field of 6 nBatch reals
              fetchR(v, rb, ((j-n) div VE)*(6*nBatch*VE) + (j-n) mod VE, VE, c0)
            else:
              fetchR(v, rb, int ro[j-n], int rst[j-n], c0)
        for i in gpuRange(nkw):
          when W == 1:
            let k = if q == 0: int od[j0 + i] else: i0 + i
          else:
            let k = if q == 0: int(od[(j1 + i) div VE])*VE + (j1 + i) mod VE else: i0 + i
          let ko = uo(VE, k, nl)
          var acc {.noInit.}: array[6*C,E]
          forStatic c, 0, 6*C-1: acc[c] = gpuTo(E, 0)
          forStatic mu, 0, 3:
            forStatic fb, 0, 1:
              when W == 1:
                let jj = int nb[(4*fb+mu)*n + k]
                const pw = 0
              else:  # as dslash
                let t = int nb[(4*fb+mu)*(n div VE) + k div VE]
                let pm = t mod V
                let pw = pm mod W
                let jj = (t div V)*VE + ((k mod VE) xor (pm div W))
              let j = if nl == 12 and jj < 0: -1-jj else: jj
              let e = if jj < 0: gpuTo(E, -1) else: gpuTo(E, 1)
              var mm {.noInit.}: array[18,E]
              var v {.noInit.}: array[6,E]
              when fb == 0: load(mm, lf, nl*mu*n + ko, VE, e, nl, r64, fm)
              elif fw:
                if j < n: load(mm, lf, nl*mu*n + uo(VE, j, nl), VE, e, nl, r64, fm)
                else: load(mm, lh, lhAt(VE, j-n, nl), lhSt(VE, nr), e, nl, r64, fm)
              else: load(mm, lb, nl*mu*n + ko, VE, e, nl, r64, fm)
              when fb == 1 and fw: swapLanes(acc, pw)  # the hops run in the lanes of the neighbor
              forStatic js, 0, C-1:
                fetch(v, j, pickS(xe, js), 6*pickS(so, js))
                when fb == 0:
                  swapLanes(v, pw)
                  hopm(acc, mm, v, js, true)
                else: hopAm(acc, mm, v, js, true)
              when fb == 1 and fw: swapLanes(acc, pw)
          let yo = vo(VE, k)
          forStatic js, 0, C-1:
            let aj = pickS(a, js)
            let bj = pickS(b, js)
            let yj = pickS(ye, js)
            let dj = pickS(de, js)
            let sj = pickS(so, js)
            tailB(acc, js, aj, bj, yj, dj, yo, VE)
            when send and W == 1:
              var w {.noInit.}: array[6,E]
              forStatic c, 0, 5: w[c] = acc[6*js+c]
              sendSite(sl, sd, st, nsl, n, k, 6*sj, w)
            when dot: dotB(acc, js, yj, yo, rs, sj, ne, (when W == 1: j0 else: j1) + i, fx, xa, xs, xst, xw, VE, normD)
      when send and W > 1:
        if j0 == 0: s.exB[q].packB(dT, so)  # the sites with send slots come first
  template comp(r64, fm: static bool) =
    if s.nl == 12:
      if s.lb == nil: kern(12, true, r64, fm) else: kern(12, false, r64, fm)
    else:
      if s.lb == nil: kern(14, true, r64, fm) else: kern(14, false, r64, fm)
  if s.nl == 18:
    if s.lb == nil: kern(18, true, false, false) else: kern(18, false, false, false)
  else:
    when T is float32:
      if s.recon64: comp(true,false)
      elif s.reconFma: comp(false,true)
      else: comp(false,false)
    else: comp(false,false)

proc applyMfullB[V: static int; C: static int](s: StagGpu[V,float]; r, x: array[C, ptr UncheckedArray[float]];
                                             m: array[C, float]; so: array[C, int]) =
  ## r_j = (m_j + D/2) x_j on all sites, oddMass(m_j) x_j,o for m_j x_j,o as
  ## solveM takes it, with shared links and exchanges.
  var h, mo: array[C, float]
  for j in 0..<C:
    h[j] = 0.5
    mo[j] = oddMass(m[j])
  for q in 0..1:
    getDefaultComm().barrier
    s.exB[1-q].packB(x, so)
    s.exB[1-q].start
    s.exB[1-q].wait
    s.dslashB(q, r, x, x, s.exB[1-q].rbuf, (if q == 0: m else: mo), h, so, nil, dot = false, send = false)

proc applyD2eeCGB[V: static int; C: static int; T](s: StagGpu[V,T]; w, r, t: array[C, ptr UncheckedArray[T]];
                                                   m2: array[C, float]; so: array[C, int];
                                                   classic: static bool = false): array[2*nBatch, float] =
  ## applyD2eeCG for C systems, returning r_j.r_j and w_j.r_j at 2 so_j and 2 so_j + 1
  var a, z, o, mo: array[C, T]
  for j in 0..<C:
    a[j] = T(4*m2[j])
    o[j] = T(1)
    mo[j] = T(-1)
  let rb = when classic: s.exB[0].rbuf else: s.rhB
  let rs = s.redB
  s.dslashB(1, t, r, r, rb, z, o, so, nil, dot = false, send = true, nowait = true)
  s.exB[1].start
  if s.split:
    s.dslashB(0, w, t, r, nil, a, mo, so, rs, dot = true, send = not classic, s.ne - s.nin, s.nin, nowait = true, normD = classic)
    s.exB[1].wait
    s.dslashB(0, w, t, r, s.exB[1].rbuf, a, mo, so, rs, dot = true, send = not classic, 0, s.ne - s.nin, normD = classic)
    gpuWaitAsync()
  else:
    s.exB[1].wait(sync = false)
    s.dslashB(0, w, t, r, s.exB[1].rbuf, a, mo, so, rs, dot = true, send = not classic, nowait = true, normD = classic)
  when not classic: s.exB[0].start
  if s.fixed:  # the site sums in a fixed order, as applyD2eeCG
    var r: array[2*nBatch, float]
    sumFixed(r, rs, cast[ptr UncheckedArray[float]](addr s.redB[2*nBatch*s.ne]), s.hredB, 2*nBatch, s.ne)
    for j in so:
      for c in 2*j..2*j+1: result[c] = r[c]
  else:
    var r: array[2*nBatch, float]
    s.sxB.read(r)
    for j in so:
      for c in 2*j..2*j+1: result[c] = r[c]
  getDefaultComm().allReduce(addr result[0], 2*nBatch)
  when defined(stagWorkCount): inc stagWork.reductions

proc updateB[V: static int; C: static int; T,U](s: StagGpu[V,T]; x: array[C, ptr UncheckedArray[U]]; so: array[C, int];
                                              r, p, sv, w: ptr UncheckedArray[T]; a, b: array[C, T]; ax: array[C,U]) =
  ## update for C systems with a_j and b_j; r, p, sv, w hold the slots one
  ## after the other, 6 ne reals each, system j in slot so_j.  Over the
  ## element type of the kernels as update.
  const W = gpuLanes(T, V)
  const VE {.used.} = V div W
  type E = gpuElem(T, W)
  type EU {.used.} = gpuElem(U, W)
  let n6 = 6*s.ne div W
  let nr = s.exB[0].nrecv div W
  let r = cast[ptr UncheckedArray[E]](r)
  let p = cast[ptr UncheckedArray[E]](p)
  let sv = cast[ptr UncheckedArray[E]](sv)
  let w = cast[ptr UncheckedArray[E]](w)
  let wh = cast[ptr UncheckedArray[E]](s.exB[0].rbuf)
  let rh = cast[ptr UncheckedArray[E]](s.rhB)
  let sh = cast[ptr UncheckedArray[E]](s.shB)
  let ro {.used.} = s.exB[0].rofs
  let rst {.used.} = s.exB[0].rstr
  let xe = cast[array[C, ptr UncheckedArray[EU]]](x)
  unpackB(xe, C)
  unpackB(so, C)
  unpackB(a, C)
  unpackB(b, C)
  unpackB(ax, C)
  let nc = C*n6
  let nch = 6*C*nr
  onGpuQueue(nc):
    for t in gpuRange(nc):
      let js = t div n6
      let o = t - js*n6
      let i = pickB(so, js, C)*n6 + o
      let aj = pickB(a, js, C)
      let bj = pickB(b, js, C)
      let pk = r[i] + bj*p[i]
      let sk = fmadd(bj, sv[i], w[i])  # rounds as the halo copies below, see update
      p[i] = pk
      sv[i] = sk
      when U is T: pickB(xe, js, C)[o] += aj*pk
      else: pickB(xe, js, C)[o] += pickB(ax,js,C)*gpuTo(EU, pk)
      r[i] = fmadd(-aj, sk, r[i])
    for t in gpuRange(nch):
      let c = t div nr
      let js = c div 6
      let cc = 6*pickB(so, js, C) + c - 6*js
      let u = t - c*nr
      when W == 1:
        let k = int ro[u] + cc*int rst[u]
      else:  # the halo in the layout of a field of 6 nBatch reals
        let k = (u div VE)*(6*nBatch*VE) + cc*VE + u mod VE
      let sk = fmadd(pickB(b, js, C), sh[k], wh[k])
      sh[k] = sk
      rh[k] = fmadd(-pickB(a, js, C), sk, rh[k])

type CgB[T] = object
  ## the systems in the nBatch slots of the batched CG: slot j iterates on
  ## x_j from startB until |res_j|^2 <= stop_j or its_j = mits_j
  x: array[nBatch, ptr UncheckedArray[T]]
  m2, stop, alpha, beta, r2: array[nBatch, float]
  its, mits: array[nBatch, int]
  act, fresh: int  # the slots iterating, those of them started since the last hop

proc startB[V: static int; T,U](s: StagGpu[V,T]; c: var CgB[U]; j: int; x: ptr UncheckedArray[U]; b: ptr UncheckedArray[T];
                              m, stop: float; mits: int) =
  ## slot j solves A x_e = b_e from x_e = 0: r = b, p = s = 0, the halo of r
  ## exchanged by the next stepB
  countStart(T)
  let n6 = 6*s.ne
  let o = j*n6
  let ra = s.vecB[0]
  let pa = s.vecB[1]
  let sa = s.vecB[2]
  onGpu(n6):
    for i in gpuRange(n6):
      x[i] = U(0)
      ra[o + i] = b[i]
      pa[o + i] = T(0)
      sa[o + i] = T(0)
  c.x[j] = x
  c.m2[j] = m*m
  c.stop[j] = stop
  c.its[j] = 0
  c.mits[j] = mits
  c.act = c.act or (1 shl j)
  c.fresh = c.fresh or (1 shl j)

proc stepB[V: static int; T,U](s: StagGpu[V,T]; c: var CgB[U]; verb: int): int =
  ## Iterates the slots in c.act, the kernels as wide as the slots
  ## iterating, until some stop, and returns those; the next update of the
  ## others is queued.  s.vecB[0..3] hold r, p, s, w of the slots one after
  ## the other, 6 ne reals each, s.vecB[4] t with 6 n.
  let n6 = 6*s.ne
  let ra = s.vecB[0]
  let pa = s.vecB[1]
  let sa = s.vecB[2]
  let wa = s.vecB[3]
  let rr = sysB(ra, n6)
  let w = sysB(wa, n6)
  let t = sysB(s.vecB[4], 6*s.n)
  if c.fresh != 0:  # the halo copies r = b and s = 0 of the slots started
    forActive(c.fresh):
      s.exB[0].packB(sel(C, rr, so), so)
    s.exB[0].start
    s.exB[0].wait
    let nr = s.exB[0].nrecv
    let ro = s.exB[0].rofs
    let rst = s.exB[0].rstr
    let hb = s.exB[0].rbuf
    let rh = s.rhB
    let sh = s.shB
    forActive(c.fresh):
      unpackB(so, C)
      onGpu(6*C*nr):
        for u in gpuRange(6*C*nr):
          let cc = u div nr
          let js = cc div 6
          let k = int ro[u - cc*nr] + (6*pickB(so, js, C) + cc - 6*js)*int rst[u - cc*nr]
          rh[k] = hb[k]
          sh[k] = T(0)
  while true:
    var gd: array[2*nBatch, float]
    forActive(c.act):
      gd = s.applyD2eeCGB(sel(C, w, so), sel(C, rr, so), sel(C, t, so), sel(C, c.m2, so), so)
    var d = 0
    for j in 0..<nBatch:
      if (c.act and (1 shl j)) != 0:
        let fresh = (c.fresh and (1 shl j)) != 0
        let prev = c.r2[j]
        if not fresh: inc c.its[j]
        c.r2[j] = gd[2*j]
        if c.r2[j] <= c.stop[j] or c.its[j] >= c.mits[j]:
          d = d or (1 shl j)
        else:
          c.beta[j] = if fresh: 0.0 else: gd[2*j]/prev
          let den = if fresh: gd[2*j+1] else: gd[2*j+1] - c.beta[j]*gd[2*j]/c.alpha[j]
          if den <= 0.0: d = d or (1 shl j)
          else: c.alpha[j] = gd[2*j]/den
    c.fresh = 0
    c.act = c.act and not d
    if verb > 1:
      echo "GPU CGB iterations: ", c.its, "  r2: ", c.r2
    s.exB[0].wait(sync = c.act == 0)
    if c.act != 0:
      forActive(c.act):
        var a, bb: array[C, T]
        var ax: array[C,U]
        for q in 0..<C:
          a[q] = T(c.alpha[so[q]])
          bb[q] = T(c.beta[so[q]])
          ax[q] = U(c.alpha[so[q]])
        s.updateB(sel(C, c.x, so), so, ra, pa, sa, wa, a, bb,ax)
    if d != 0: return d

proc cgR[V: static int](s: StagGpu[V,float64]; ss: StagGpu[V,float32];
                        x,b: array[nBatch,ptr UncheckedArray[float64]];
                        m,stop: array[nBatch,float]; mits: array[nBatch,int];
                        act,verb: int; bat: static bool): CgResult =
  ## Conventional CG with reliable residuals. Each slot retains its own
  ## residual history; a reliable update pauses only the slots requesting it.
  const nc = when bat: 2*nBatch else: 2
  let ne = s.ne
  let n6 = 6*ne
  let nall = 6*s.n
  let ctl = ss.ctrl
  let fx = ss.fixed
  let mb = ctl.beta
  template slots(a,step: untyped): untyped =
    when bat: sysB(a,step)
    else:
      block:
        var z: array[nBatch,typeof(a)]
        z[0] = a
        z
  let rr = slots((when bat: ss.vecB[0] else: ss.vec[0]),n6)
  let pp = slots((when bat: ss.vecB[1] else: ss.vec[1]),n6)
  let ap = slots((when bat: ss.vecB[3] else: ss.vec[3]),n6)
  let tt = slots((when bat: ss.vecB[4] else: ss.vec[4]),nall)
  let es = slots((when bat: ss.vecB[6] else: ss.vec[6]),n6)
  let ed = slots((when bat: s.vecB[2] else: s.vec[0]),n6)
  let rd = slots((when bat: s.vecB[3] else: s.vec[1]),n6)
  let td = slots((when bat: s.vecB[4] else: s.vec[2]),nall)
  let rs = when bat: ss.redB else: ss.red
  let host = when bat: ss.hredB else: ss.hred
  let ws = cast[ptr UncheckedArray[float]](addr rs[nc*ne])
  let eps = ctl.floor*epsilon(float64)
  var r2,r0,rmax,alpha,beta,m2,bn,an,flr: array[nBatch,float]
  var ni,nt,last: array[nBatch,int]
  var live = act
  for j in 0..<nBatch:
    if (act and (1 shl j)) != 0:
      countStart(float32)
      let xj = x[j]
      let bj = b[j]
      let rj = rr[j]
      let pj = pp[j]
      let ej = ed[j]
      let sj = es[j]
      onGpu(n6):
        for i in gpuRange(n6):
          xj[i] = 0.0
          ej[i] = 0.0
          sj[i] = 0.0
          rj[i] = float32(bj[i])
          pj[i] = float32(bj[i])
      r2[j] = s.redot(bj,bj)
      m2[j] = m[j]*m[j]
  getDefaultComm().allReduce(addr r2[0],nBatch)
  when defined(stagWorkCount): inc stagWork.reductions
  for j in 0..<nBatch:
    if (act and (1 shl j)) != 0:
      r0[j] = sqrt(r2[j])
      rmax[j] = r0[j]
      bn[j] = r0[j]
      flr[j] = eps*bn[j]
      result.r2[j] = r2[j]
      if r2[j] <= stop[j] or mits[j] == 0: live = live and not (1 shl j)

  let sx = when bat: ss.sxB else: ss.sx
  let xa = sx.a
  let xs = sx.s
  let xst = sx.st
  template putPair(slot,k,a,b,ne: untyped) =  # ne of the kernel: its copy of the count
    if fx:
      rs[(2*slot)*ne+k] = a
      rs[(2*slot+1)*ne+k] = b
    else:
      let kx = 1 + 2*slot*xs + (k and (xs-1))
      sumXAdd(xa,kx,xst,xw,a)
      sumXAdd(xa,kx+xs,xst,xw,b)

  template sums(mask: int): untyped =
    block:
      var val: array[2*nBatch,float]
      if fx:
        var tmp: array[nc,float]
        sumFixed(tmp,rs,ws,host,nc,ne)
        for j in 0..<nBatch:
          if (mask and (1 shl j)) != 0:
            val[2*j] = tmp[2*j]
            val[2*j+1] = tmp[2*j+1]
      else:
        var tmp: array[nc,float]
        sx.read(tmp)
        for j in 0..<nBatch:
          if (mask and (1 shl j)) != 0:
            val[2*j] = tmp[2*j]
            val[2*j+1] = tmp[2*j+1]
      getDefaultComm().allReduce(addr val[0],nc)
      when defined(stagWorkCount): inc stagWork.reductions
      val

  while live != 0:
    var pa: array[2*nBatch,float]
    forActive(live):
      when bat:
        ss.exB[0].packB(sel(C,pp,so),so)
        ss.exB[0].start
        ss.exB[0].wait
        pa = ss.applyD2eeCGB(sel(C,ap,so),sel(C,pp,so),sel(C,tt,so),sel(C,m2,so),so,classic=true)
      else:
        ss.ex[0].pack(pp[0])
        ss.ex[0].start
        ss.ex[0].wait
        let z = ss.applyD2eeCG(ap[0],pp[0],tt[0],m2[0],classic=true)
        pa[0] = z[0]
        pa[1] = z[1]
    let old = r2
    var bad = 0
    for j in 0..<nBatch:
      if (live and (1 shl j)) != 0:
        if result.its[j] == 0: an[j] = sqrt(pa[2*j])/bn[j]
        if pa[2*j+1] <= 0.0:
          bad = bad or (1 shl j)
          alpha[j] = 0.0
        else: alpha[j] = r2[j]/pa[2*j+1]
    block:
      forActive(live):
        let rv = sel(C,rr,so)
        let av = sel(C,ap,so)
        let aa = sel(C,alpha,so)
        unpackB(rv,C); unpackB(av,C)
        unpackB(aa,C); unpackB(so,C)
        if not fx: sx.terms(ne)
        let xw = sx.w
        onGpu(C*ne):
          for t in gpuRange(C*ne):
            let js = t div ne
            let k = t-js*ne
            let o = vo(V,k)
            let r = pickB(rv,js,C)
            let a = pickB(av,js,C)
            let aj = pickB(aa,js,C)
            var rn,dn = 0.0
            forStatic c,0,5:
              let i = o+c*V
              let prev = r[i]
              let v = fmadd(-float32(aj),a[i],prev)
              r[i] = v
              rn += float(v)*float(v)
              if mb: dn += float(v)*float(v-prev)
            putPair(pickB(so,js,C),k,rn,dn,ne)
    let norm = sums(live)
    var ru = bad
    var check = 0
    for j in 0..<nBatch:
      if (live and (1 shl j)) != 0:
        if (bad and (1 shl j)) == 0: inc result.its[j]
        r2[j] = norm[2*j]
        let sig = norm[2*j+1]
        beta[j] = (if mb and sig>=0.0: sig else: r2[j])/old[j]
        let rn = sqrt(r2[j])
        rmax[j] = max(rmax[j],rn)
        let predicted = r2[j]<=max(stop[j],flr[j]*flr[j]) or ctl.delta>0.0 and rn<ctl.delta*r0[j]
        if predicted: check = check or (1 shl j)
        if predicted or result.its[j]>=mits[j] or ctl.delta>0.0 and rn<ctl.delta*rmax[j] or
           ctl.period>0 and result.its[j]-last[j]>=ctl.period:
          ru = ru or (1 shl j)
    if ru != 0:
      template merge(wide: static bool) =
        forActive(ru):
          let xv = sel(C,x,so)
          let ev = when wide: sel(C,ed,so) else: sel(C,es,so)
          let pv = sel(C,pp,so)
          let aa = sel(C,alpha,so)
          unpackB(xv,C); unpackB(ev,C); unpackB(pv,C); unpackB(aa,C)
          onGpu(C*n6):
            for t in gpuRange(C*n6):
              let js = t div n6
              let i = t-js*n6
              let e = pickB(ev,js,C)
              let p = pickB(pv,js,C)
              let a = pickB(aa,js,C)
              when wide:
                let cur = fmadd(a,float(p[i]),e[i])
              else:
                let cur = fmadd(float32(a),p[i],e[i])
              pickB(xv,js,C)[i] += float(cur)
              e[i] = 0
      if ctl.acc64: merge(true) else: merge(false)
      forActive(ru):
        when bat:
          var z,o,a,minus: array[C,float]
          for j in 0..<C:
            o[j] = 1.0
            minus[j] = -1.0
            a[j] = 4.0*m2[so[j]]
          s.exB[0].packB(sel(C,x,so),so)
          s.exB[0].start
          s.exB[0].wait
          s.dslashB(1,sel(C,td,so),sel(C,x,so),sel(C,x,so),s.exB[0].rbuf,z,o,so,nil,dot=false,send=true)
          s.exB[1].start
          s.exB[1].wait
          s.dslashB(0,sel(C,rd,so),sel(C,td,so),sel(C,x,so),s.exB[1].rbuf,a,minus,so,nil,dot=false,send=false)
        else: s.applyD2ee(rd[0],x[0],td[0],m2[0])
        let rv = sel(C,rr,so)
        let dv = sel(C,rd,so)
        let bv = sel(C,b,so)
        let xv = sel(C,x,so)
        unpackB(rv,C); unpackB(dv,C); unpackB(bv,C); unpackB(xv,C); unpackB(so,C)
        if not fx: sx.terms(ne)
        let xw = sx.w
        onGpu(C*ne):
          for t in gpuRange(C*ne):
            let js = t div ne
            let k = t-js*ne
            let o = vo(V,k)
            let r = pickB(rv,js,C)
            let d = pickB(dv,js,C)
            let b = pickB(bv,js,C)
            let x = pickB(xv,js,C)
            var rn,yn = 0.0
            forStatic c,0,5:
              let i = o+c*V
              let v = b[i]-d[i]
              r[i] = float32(v)
              rn += v*v
              if eps>0.0: yn += x[i]*x[i]
            putPair(pickB(so,js,C),k,rn,yn,ne)
      let truth = sums(ru)
      for j in 0..<nBatch:
        if (ru and (1 shl j)) != 0:
          inc result.nres[j]
          last[j] = result.its[j]
          r2[j] = truth[2*j]
          result.r2[j] = r2[j]
          let rn = sqrt(r2[j])
          flr[j] = eps*(bn[j]+an[j]*sqrt(truth[2*j+1]))
          # Periodic updates alone do not predict monotone CG progress.
          if (check and (1 shl j)) != 0 and rn>=r0[j]:
            inc ni[j]
            inc nt[j]
          else: ni[j] = 0
          if r2[j]<=stop[j] or (rn<bn[j] and rn<=flr[j]) or result.its[j]>=mits[j] or
             (bad and (1 shl j)) != 0 or ni[j]>ctl.maxInc or nt[j]>ctl.maxTotal:
            live = live and not (1 shl j)
          r0[j] = rn
          rmax[j] = rn
      ru = ru and live
      if ctl.keep and ru != 0:
        forActive(ru):
          let rv = sel(C,rr,so)
          let pv = sel(C,pp,so)
          unpackB(rv,C); unpackB(pv,C); unpackB(so,C)
          if not fx: sx.terms(ne)
          let xw = sx.w
          onGpu(C*ne):
            for t in gpuRange(C*ne):
              let js = t div ne
              let k = t-js*ne
              let o = vo(V,k)
              let r = pickB(rv,js,C)
              let p = pickB(pv,js,C)
              var re,im = 0.0
              forStatic c,0,2:
                let i = o+2*c*V
                re += float(r[i])*float(p[i])+float(r[i+V])*float(p[i+V])
                im += float(r[i])*float(p[i+V])-float(r[i+V])*float(p[i])
              putPair(pickB(so,js,C),k,re,im,ne)
        let rp = sums(ru)
        forActive(ru):
          let rv = sel(C,rr,so)
          let pv = sel(C,pp,so)
          var re,im: array[C,float32]
          for j in 0..<C:
            re[j] = float32(rp[2*so[j]]/r2[so[j]])
            im[j] = float32(rp[2*so[j]+1]/r2[so[j]])
          unpackB(rv,C); unpackB(pv,C); unpackB(re,C); unpackB(im,C)
          onGpu(C*ne):
            for t in gpuRange(C*ne):
              let js = t div ne
              let o = vo(V,t-js*ne)
              let r = pickB(rv,js,C)
              let p = pickB(pv,js,C)
              let a = pickB(re,js,C)
              let b = pickB(im,js,C)
              forStatic c,0,2:
                let i = o+2*c*V
                p[i] = fmadd(-a,r[i],fmadd(b,r[i+V],p[i]))
                p[i+V] = fmadd(-a,r[i+V],fmadd(-b,r[i],p[i+V]))
      for j in 0..<nBatch:
        if (ru and (1 shl j)) != 0: beta[j] = if ctl.keep: r2[j]/old[j] else: 0.0
      if verb>1: echo "GPU reliable CG iterations: ", result.its, " updates: ", result.nres, " r2: ", result.r2
    template direction(wide: static bool) =
      forActive(live):
        let rv = sel(C,rr,so)
        let pv = sel(C,pp,so)
        let bb = sel(C,beta,so)
        let aa = sel(C,alpha,so)
        let ev = when wide: sel(C,ed,so) else: sel(C,es,so)
        var upd: array[C,bool]
        for j in 0..<C: upd[j] = (ru and (1 shl so[j])) == 0
        unpackB(rv,C); unpackB(pv,C); unpackB(bb,C); unpackB(aa,C); unpackB(ev,C); unpackB(upd,C)
        onGpu(C*n6):
          for t in gpuRange(C*n6):
            let js = t div n6
            let i = t-js*n6
            let r = pickB(rv,js,C)
            let p = pickB(pv,js,C)
            let b = pickB(bb,js,C)
            if pickB(upd,js,C):
              let e = pickB(ev,js,C)
              let a = pickB(aa,js,C)
              when wide: e[i] = fmadd(a,float(p[i]),e[i])
              else: e[i] = fmadd(float32(a),p[i],e[i])
            when wide: p[i] = float32(fmadd(b,float(p[i]),float(r[i])))
            else: p[i] = fmadd(float32(b),p[i],r[i])
    if ctl.acc64: direction(true) else: direction(false)

proc rhsB[V: static int](s: StagGpu[V,float]; b: array[nBatch, ptr UncheckedArray[float]]; m: array[nBatch, float];
                         act: int; full: bool): array[nBatch, float] =
  ## q_j = 4 m_j b_j,e - 2 D_eo b_j,o, b_j,o = 0 unless full, in slot j of
  ## s.vecB[5] for the slots j in act, returning the global |q_j|^2
  let n6 = 6*s.ne
  let b4 = sysB(s.vecB[5], n6)
  var a4, t2: array[nBatch, float]
  for j in 0..<nBatch:
    a4[j] = 4.0*oddMass(m[j])
    t2[j] = -2.0
  if full:
    getDefaultComm().barrier
    forActive(act):
      s.exB[1].packB(sel(C, b, so), so)
      s.exB[1].start
      s.exB[1].wait
      s.dslashB(0, sel(C, b4, so), sel(C, b, so), sel(C, b, so), s.exB[1].rbuf, sel(C, a4, so), sel(C, t2, so), so,
                nil, dot = false, send = false)
  for j in 0..<nBatch:
    if (act and (1 shl j)) != 0:
      let bj = b[j]
      let dj = b4[j]
      let mj = a4[j]
      if not full: onGpu(n6):
                     for i in gpuRange(n6): dj[i] = mj*bj[i]
      result[j] = s.redot(dj, dj)
  getDefaultComm().allReduce(addr result[0], nBatch)
  when defined(stagWorkCount): inc stagWork.reductions

proc solveMR[V: static int](s: StagGpu[V,float]; ss: StagGpu[V,float32];
                            x,b: openArray[ptr UncheckedArray[float]]; m: openArray[float];
                            sp: var openArray[SolverParams]; r2in: float; full: bool) =
  ## Batched corrections of M, with reliable CG on each even system.
  let n6 = 6*s.ne
  let nall = 6*s.n
  let rd = sysB(s.vecB[0],nall)
  let yd = sysB(s.vecB[1],nall)
  let qd = sysB(s.vecB[5],n6)
  var order = newSeq[tuple[m:float,i:int]](x.len)
  for i in 0..<x.len: order[i] = (abs(m[i]),i)
  order.sort()
  var first = 0
  while first < x.len:
    var xx,bb: array[nBatch,ptr UncheckedArray[float]]
    var ms,b2,stop,prev,odd,rq: array[nBatch,float]
    var idx,its,nr,mits: array[nBatch,int]
    var live = 0
    var verb = 0
    for j in 0..<min(nBatch,x.len-first):
      let i = order[first+j].i
      idx[j] = i
      xx[j] = x[i]
      bb[j] = b[i]
      ms[j] = m[i]
      verb = max(verb,sp[i].verbosity)
      let xi = x[i]
      let bi = b[i]
      let rj = rd[j]
      onGpu(nall):
        for k in gpuRange(nall):
          xi[k] = 0.0
          rj[k] = if full or k<n6: bi[k] else: 0.0
      let nn = s.norm2EO(rj,true)
      evenSource(ms[j], nn[1])
      b2[j] = nn[0]+nn[1]
      prev[j] = b2[j]
      odd[j] = nn[1]
      stop[j] = sp[i].r2req*b2[j]
      if b2[j]<=stop[j] or sp[i].maxits==0:
        sp[i].addSolve(0,if b2[j]>0: 1.0 else: 0.0)
      else: live = live or (1 shl j)
    var initial = true
    while live != 0:
      let q2 = s.rhsB(rd,ms,live,full or not initial)
      initial = false
      for j in 0..<nBatch:
        if (live and (1 shl j)) != 0:
          rq[j] = max(targetA(ms[j],stop[j],odd[j]),r2in*q2[j])
          mits[j] = sp[idx[j]].maxits-its[j]
      let z = cgR(s,ss,yd,qd,ms,rq,mits,live,verb,true)
      for j in 0..<nBatch:
        if (live and (1 shl j)) != 0:
          its[j] += z.its[j]
          nr[j] += z.nres[j]
      forActive(live):
        var a,h: array[C,float]
        for j in 0..<C:
          a[j] = 1.0/oddMass(ms[so[j]])
          h[j] = -0.5/oddMass(ms[so[j]])
        s.exB[0].packB(sel(C,yd,so),so)
        s.exB[0].start
        s.exB[0].wait
        s.dslashB(1,sel(C,yd,so),sel(C,yd,so),sel(C,rd,so),s.exB[0].rbuf,a,h,so,nil,dot=false,send=false)
      for j in 0..<nBatch:
        if (live and (1 shl j)) != 0:
          let xi = xx[j]
          let yj = yd[j]
          onGpu(nall):
            for k in gpuRange(nall): yj[k] += xi[k]
      forActive(live): s.applyMfullB(sel(C,rd,so),sel(C,yd,so),sel(C,ms,so),so)
      for j in 0..<nBatch:
        if (live and (1 shl j)) != 0:
          let rj = rd[j]
          let bj = bb[j]
          onGpu(nall):
            for k in gpuRange(nall): rj[k] = (if full or k<n6: bj[k] else: 0.0)-rj[k]
          let rr = s.norm2EO(rj,true)
          let val = rr[0]+rr[1]
          let i = idx[j]
          if verb>1: echo "GPU reliable M slot ", j, " iterations ", its[j], " r2/b2 ", val/b2[j]
          var done = false
          if val < prev[j] or val <= stop[j]:
            let xi = xx[j]
            let yj = yd[j]
            onGpu(nall):
              for k in gpuRange(nall): xi[k] = yj[k]
            prev[j] = val
            odd[j] = rr[1]
            done = val<=stop[j] or its[j]>=sp[i].maxits
          else:
            if verb>0: echo "GPU reliable M slot ", j, ": retrying in FP64"
            # Scalar work/exchanges are separate from every batch slot.
            prev[j] = s.correctM(xx[j],bb[j],ms[j],full,stop[j],its[j],sp[i].maxits,nil,r2in,verb,nr[j])
            done = true
          if done:
            sp[i].addSolve(its[j],prev[j]/b2[j])
            sp[i].reliable += nr[j]
            live = live and not (1 shl j)
    first += nBatch

proc solveMB[V: static int](s: StagGpu[V,float]; x, b: openArray[ptr UncheckedArray[float]]; m: openArray[float];
                            sp: var openArray[SolverParams]; ss: ptr StagGpu[V,float32]; r2in: float;
                            full: bool; U: typedesc) =
  ## solveM of the systems j, x_j = M(m_j)^-1 b_j, b_j,o = 0 unless full,
  ## each stopping as solveM of one system with sp_j: at its request, at
  ## sp_j.maxits, or when a correction no longer reduces its residual.  The
  ## slots of the batched CG take the systems lightest first, a slot the
  ## next one when its system stops and got x_o and correctM on its own, as
  ## by solveM of one system.  With ss, each single precision CG produces
  ## a correction y for M y = r; x += y and r = b - M x in double decide
  ## whether to restart.  Up to nBatch systems share those steps once all
  ## their single precision CGs stopped.
  let ns = x.len
  if ss != nil and ss[].ctrl.kind == 1:
    s.solveMR(ss[],x,b,m,sp,r2in,full)
    return
  let n6 = 6*s.ne
  let na = 6*s.n
  let verb = sp[0].verbosity
  let b4 = sysB(s.vecB[5], n6)
  let trial = sysB(s.vecB[6],6*s.n)
  var o = newSeq[(float, int)](ns)  # (|m_j|, j), lightest first
  for j in 0..<ns: o[j] = (abs(m[j]), j)
  o.sort
  var q = 0  # the systems taken
  var sl: array[nBatch, int]  # the system in each slot
  var q2, bb, rq: array[nBatch, float]  # its |q|^2, |b|^2 and CG target
  var fr = (1 shl nBatch) - 1  # the free slots
  template take: int =
    ## the free slots take the next systems, q in s.vecB[5]; the slots taken
    var a = 0
    var bs: array[nBatch, ptr UncheckedArray[float]]
    var ms: array[nBatch, float]
    for j in 0..<nBatch:
      if (fr and (1 shl j)) != 0 and q < ns:
        let i = o[q][1]
        inc q
        sl[j] = i
        bs[j] = b[i]
        ms[j] = m[i]
        a = a or (1 shl j)
    if a != 0:
      let r = s.rhsB(bs, ms, a, full)
      for j in 0..<nBatch:
        if (a and (1 shl j)) != 0:
          let i = sl[j]
          let b2 = s.norm2EO(b[i], full)
          evenSource(m[i], b2[1])
          q2[j] = r[j]
          bb[j] = b2[0] + b2[1]
          rq[j] = targetA(m[i], sp[i].r2req*bb[j], b2[1])
    fr = fr and not a
    a
  template finish(j: int; itn: int) =
    ## x_o of the system in slot j, correctM, its statistics; the slot free
    let i = sl[j]
    var its = itn
    let yj = trial[j]
    let xi = x[i]
    let bj = b[i]
    let rd = s.vec[7]
    s.reconO(yj,bj,m[i],full)
    s.applyMfull(rd,yj,m[i],oddMass(m[i]))
    onGpu(na):
      for k in gpuRange(na): rd[k] = (if full or k<n6: bj[k] else: 0.0)-rd[k]
    let rr = s.norm2EO(rd,true)
    let accept = rr[0]+rr[1] < bb[j] or rr[0]+rr[1] <= sp[i].r2req*bb[j]
    onGpu(na):
      for k in gpuRange(na): xi[k] = if accept: yj[k] else: 0.0
    var nr = 0
    let r2 = s.correctM(x[i], b[i], m[i], full, sp[i].r2req*bb[j], its, sp[i].maxits, ss, r2in, verb,nr)
    sp[i].addSolve(its, if bb[j] > 0: r2/bb[j] else: 0.0)
    sp[i].reliable += nr
    fr = fr or (1 shl j)
  if ss == nil:
    var st: CgB[float64]
    while q < ns or st.act != 0:
      let a = take
      for j in 0..<nBatch:
        if (a and (1 shl j)) != 0:
          let i = sl[j]
          if q2[j] <= rq[j]:  # x_e = 0 meets the target, as for b = 0
            let yj = trial[j]
            onGpu(n6):
              for k in gpuRange(n6): yj[k] = 0.0
            finish(j, 0)
          else: s.startB(st, j, trial[j], b4[j], m[i], rq[j], sp[i].maxits)
      if st.act == 0: continue
      let d = s.stepB(st, verb)
      for j in 0..<nBatch:
        if (d and (1 shl j)) != 0: finish(j, st.its[j])
  else:
    let nall = 6*s.n
    let rd = sysB(s.vecB[0], nall)  # full residuals of M, also the correction sources
    let yd = sysB(s.vecB[1], nall)  # full corrections, reconstructed from the single CGs
    let rs = sysB(ss.vecB[5], n6)
    let e = when U is float64: yd else: sysB(ss.vecB[6], n6)
    var st: CgB[U]
    var its: array[nBatch, int]
    var r2: array[nBatch, float]
    var d = 0  # the slots whose single precision CG stopped
    while true:
      var go = 0  # the slots ready for a single precision correction
      if d != 0:
        var xs: array[nBatch, ptr UncheckedArray[float]]
        var ms: array[nBatch, float]
        for j in 0..<nBatch:
          if (d and (1 shl j)) != 0:
            its[j] += st.its[j]
            xs[j] = x[sl[j]]
            ms[j] = m[sl[j]]
            when U isnot float64: s.convert(yd[j], e[j])
        forActive(d):
          var a, b: array[C, float]
          for j in 0..<C:
            a[j] = 1.0/oddMass(ms[so[j]])
            b[j] = -0.5/oddMass(ms[so[j]])
          s.exB[0].packB(sel(C, yd, so), so)
          s.exB[0].start
          s.exB[0].wait
          s.dslashB(1, sel(C, yd, so), sel(C, yd, so), sel(C, rd, so), s.exB[0].rbuf,
                    a, b, so, nil, dot = false, send = false)
        for j in 0..<nBatch:
          if (d and (1 shl j)) != 0:
            let xi = xs[j]
            let yj = yd[j]
            onGpu(nall):
              for k in gpuRange(nall): yj[k] += xi[k]
        forActive(d):
          s.applyMfullB(sel(C, rd, so), sel(C, yd, so), sel(C, ms, so), so)
        for j in 0..<nBatch:
          if (d and (1 shl j)) != 0:
            let i = sl[j]
            let rj = rd[j]
            let bj = b[i]
            onGpu(nall):
              for k in gpuRange(nall): rj[k] = (if full or k < n6: bj[k] else: 0.0) - rj[k]
            let rr = s.norm2EO(rj, true)
            let r = rr[0] + rr[1]
            let stop = sp[i].r2req*bb[j]
            if verb > 1:
              echo "GPU solveM batch slot: ", j, "  iterations: ", its[j], "  |b - M x|^2: ", r, "  requested: ", stop
            var done = false
            var nr = 0
            if r < r2[j] or r <= stop:
              let xi = xs[j]
              let yj = yd[j]
              onGpu(nall):
                for k in gpuRange(nall): xi[k] = yj[k]
              r2[j] = r
              done = r<=stop or its[j]>=sp[i].maxits
              if not done:
                rq[j] = targetA(m[i],stop,rr[1])
                go = go or (1 shl j)
            else:
              if verb>0: echo "GPU solveM batch slot ", j, ": retrying in FP64"
              r2[j] = s.correctM(x[i],b[i],m[i],full,stop,its[j],sp[i].maxits,nil,r2in,verb,nr)
              done = true
            if done:
              sp[i].addSolve(its[j],if bb[j]>0: r2[j]/bb[j] else: 0.0)
              sp[i].reliable += nr
              fr = fr or (1 shl j)
        if go != 0:
          var ms: array[nBatch, float]
          for j in 0..<nBatch: ms[j] = m[sl[j]]
          let rr = s.rhsB(rd, ms, go, true)
          for j in 0..<nBatch:
            if (go and (1 shl j)) != 0: q2[j] = rr[j]
      let a = take
      for j in 0..<nBatch:
        if (a and (1 shl j)) != 0:  # x = 0, r = b, ignoring the odd source unless full
          let xi = x[sl[j]]
          let rj = rd[j]
          let bj = b[sl[j]]
          onGpu(nall):
            for k in gpuRange(nall):
              xi[k] = 0.0
              rj[k] = if full or k < n6: bj[k] else: 0.0
          its[j] = 0
          r2[j] = bb[j]
      go = go or a
      for j in 0..<nBatch:
        if (go and (1 shl j)) != 0:
          let i = sl[j]
          ss[].convert(rs[j], b4[j])
          ss[].startB(st, j, e[j], rs[j], m[i], targetS(q2[j], rq[j], r2in), sp[i].maxits - its[j])
      if st.act == 0: break
      d = ss[].stepB(st, verb)
      while ns <= nBatch and st.act != 0:  # started together: restart together, the hops shared
        d = d or ss[].stepB(st, verb)

proc solveM*[V: static int](s: StagGpu[V,float]; x,b: openArray[ptr UncheckedArray[float]]; m: openArray[float];
                            sp: var openArray[SolverParams]; ss: ptr StagGpu[V,float32] = nil; r2in = 1e-6;
                            full = false) =
  ## The systems share the time in proportion to their iterations, so each
  ## that iterates records the rate of all, and in equal parts when none
  ## iterates; flops count each system's iterations as solveEE.
  ## One system takes solveM of one, which records its own time and flops.
  if x.len == 1:
    s.solveM(x[0], b[0], m[0], sp[0], ss, r2in, full)
    return
  let t0 = epochTime()
  var its0 = newSeq[int](sp.len)
  for i in 0..<sp.len: its0[i] = sp[i].iterations
  if ss != nil and ss[].ctrl.kind == 2 and ss[].ctrl.acc64:
    s.solveMB(x,b,m,sp,ss,r2in,full,float64)
  else:
    s.solveMB(x,b,m,sp,ss,r2in,full,float32)
  let secs = epochTime() - t0
  var n = 0
  for i in 0..<sp.len: n += sp[i].iterations - its0[i]
  for i in 0..<sp.len:
    let k = sp[i].iterations - its0[i]
    sp[i].seconds += (if n > 0: secs*float(k)/float(n) else: secs/float(sp.len))
    sp[i].flops += float((2*8*72 + 60)*s.ne*k)

proc outerB[V: static int; C: static int](s: StagGpu[V,float]; f: ptr UncheckedArray[float];
                                         x: array[C, ptr UncheckedArray[float]]; t: array[C, float];
                                         so: array[C, int]) =
  ## f_mu(y) += sum_j t_j x_j(y) x_j(y+mu)^+ over all sites, the remote
  ## neighbors of x_j through slot so_j of both exchanges
  getDefaultComm().barrier
  for q in 0..1:
    s.exB[q].packB(x, so)
    s.exB[q].start
  for q in 0..1: s.exB[q].wait
  let n = s.n
  let ne = s.ne
  let nl = s.nl
  let nb = s.nbr
  let ro0 = s.exB[0].rofs
  let rs0 = s.exB[0].rstr
  let rb0 = s.exB[0].rbuf
  let ro1 = s.exB[1].rofs
  let rs1 = s.exB[1].rstr
  let rb1 = s.exB[1].rbuf
  unpackB(x, C)
  unpackB(t, C)
  unpackB(so, C)
  onGpu(4*n):
    for i in gpuRange(4*n):
      let mu = i div n
      let k = i - mu*n
      let jj = int nb[mu*n + k]
      let j = if nl == 12 and jj < 0: -1-jj else: jj
      let yo = vo(V, k)
      var acc {.noInit.}: array[18, float]
      forStatic e, 0, 17: acc[e] = 0.0
      forStatic js, 0, C-1:
        let xj = pickS(x, js)
        let tj = pickS(t, js)
        var v {.noInit.}: array[6, float]
        if j < n:
          let oj = vo(V, j)
          forStatic c, 0, 5: v[c] = xj[oj + c*V]
        else:
          let p = j - n
          let c0 = 6*pickS(so, js)
          if k < ne:  # an odd neighbor
            let op = int ro1[p]
            let sk = int rs1[p]
            forStatic c, 0, 5: v[c] = rb1[op + (c0+c)*sk]
          else:
            let op = int ro0[p]
            let sk = int rs0[p]
            forStatic c, 0, 5: v[c] = rb0[op + (c0+c)*sk]
        forStatic a, 0, 2:
          forStatic b, 0, 2:
            acc[6*a+2*b] += tj*(xj[yo + 2*a*V]*v[2*b] + xj[yo + (2*a+1)*V]*v[2*b+1])
            acc[6*a+2*b+1] += tj*(xj[yo + (2*a+1)*V]*v[2*b] - xj[yo + 2*a*V]*v[2*b+1])
      let o = 18*mu*n + lo18(V, k)
      forStatic e, 0, 17: f[o + e*V] += acc[e]

proc outerM*[V: static int](s: StagGpu[V,float]; f: ptr UncheckedArray[float]; x: openArray[ptr UncheckedArray[float]];
                            t: openArray[float]) =
  ## outerM of the vectors x_j with t_j, nBatch in a kernel:
  ## f_mu(y) += sum_j t_j x_j(y) x_j(y+mu)^+.  Needs newStagGpu(batch = true).
  var k = 0
  while k < x.len:
    let nc = min(nBatch, x.len - k)
    var xg: array[nBatch, ptr UncheckedArray[float]]
    var tg: array[nBatch, float]
    for j in 0..<nc:
      xg[j] = x[k+j]
      tg[j] = t[k+j]
    forActive((1 shl nc) - 1):
      s.outerB(f, sel(C, xg, so), sel(C, tg, so), so)
    k += nc

proc hopOE*[V: static int](s: StagGpu[V,float]; y, x: openArray[ptr UncheckedArray[float]]; c: float) =
  ## y_j,o = c D_oe x_j,e for the vectors j, nBatch at a time, with the D of
  ## dslash, twice that of applyMfull; y_j,e unchanged.  Needs
  ## newStagGpu(batch = true).
  var k = 0
  while k < x.len:
    let nc = min(nBatch, x.len - k)
    var xg, yg: array[nBatch, ptr UncheckedArray[float]]
    var z, cg: array[nBatch, float]
    for j in 0..<nc:
      xg[j] = x[k+j]
      yg[j] = y[k+j]
      cg[j] = c
    getDefaultComm().barrier
    forActive((1 shl nc) - 1):
      let xs = sel(C, xg, so)
      let ys = sel(C, yg, so)
      s.exB[0].packB(xs, so)
      s.exB[0].start
      s.exB[0].wait
      s.dslashB(1, ys, xs, ys, s.exB[0].rbuf, sel(C, z, so), sel(C, cg, so), so, nil, dot = false, send = false)
    k += nc
