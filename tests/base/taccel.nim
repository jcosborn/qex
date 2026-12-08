import testutils
import qex, base/hyper, gauge
import gauge/gaugeGpu
import comms/[gather, halo, halogpu]
import backend/[accel, cgfield]

# The kernels of backend/accel, which the CPU backend runs on the host:
# queued kernels run in order, sumFixed and gpuSum add in an order fixed by
# the number of terms, and GpuHaloEx brings the neighbors x+-mu of the sites
# of either parity, as stagGpu takes them: local, in another lane, or
# received from another rank.

qexInit()

proc dev(n: int): ptr UncheckedArray[float] =
  cast[ptr UncheckedArray[float]](gpuMalloc(max(n, 1)*sizeof(float)))

proc host[T](d: ptr UncheckedArray[T]; n: int): seq[T] =
  result = newSeq[T](n)
  if n > 0: gpuMemCpyToCpu(addr result[0], d, n*sizeof(T))

proc site(lo: auto; e, k: int; o: seq[int32]): int =
  ## global lex index of lane k of outer site e, shifted by o
  let xs = lo.vcoords(e)
  var x = newSeq[int](lo.nDim)
  for d in 0..<lo.nDim:
    x[d] = (int(xs[d][k]) + int(o[d]) + lo.physGeom[d]) mod lo.physGeom[d]
  lexIndex(x, lo.physGeom)

proc checkHalo(lo: auto; reps: int): float =
  ## Mismatches of the neighbors x+-mu of the sites x of each parity, local
  ## or through a GpuHaloEx of the other parity, over reps exchanges of
  ## fields with ne reals per site: real c of site y is 8 lex(y) + c + rep/2.
  ## With blocks the receive buffer is read in the layout of a field, and
  ## the positions between the messages hold zeros.
  const V = lo.V
  const ne = 3
  let nd = lo.nDim
  let no = lo.nSitesOuter
  let n = V*no
  let c = getDefaultComm()
  var w = newSeq[int](nd)
  for d in 0..<nd: w[d] = 1
  let hl = lo.makeHaloLayout(w, w)
  var offs: seq[seq[int32]]
  for mu in 0..<nd:
    for s in [1, -1]:
      var o = newSeq[int32](nd)
      o[mu] = int32 s
      offs.add o
  let z = newSeq[int32](nd)
  let f = dev(ne*n)
  var hf = newSeq[float](ne*n)
  for ps in 0..5:  # parity of the sites sent; then the same with the halo as sites, with blocks
    let p = ps mod 2
    let st = ps div 2 == 1
    let bl = ps div 2 == 2
    let hm = hl.makeHaloMap(c, offs, p, sites = false)
    let ex = newGpuHaloEx[float](hm.gather, ne, n, V, c, sites = st, blocks = bl)
    let src = hl.haloSource(hm.gather, sites = st, blocks = bl)
    let ro = host(ex.rofs, ex.nrecv)
    let rs = host(ex.rstr, ex.nrecv)
    var used = newSeq[bool](ex.nrecv)  # with blocks: the positions of received lanes
    if bl:
      for q in recvPos(hm.gather, V): used[q] = true
      for q in 0..<ex.nrecv:  # the layout of a field
        if ro[q] != int32((q div V)*ne*V + q mod V) or rs[q] != V: result += 1
      for b in blockStarts(hm.gather.rmsginfo, V):
        if b mod V != 0: result += 1
    let q = 1 - p
    let o0 = if q == 0: 0 else: lo.nEvenOuter
    let o1 = if q == 0: lo.nEvenOuter else: no
    for rep in 0..<reps:
      for e in 0..<no:
        for k in 0..<V:
          for a in 0..<ne:
            hf[(e*ne + a)*V + k] = float(8*lo.site(e, k, z) + a) + 0.5*float(rep)
      gpuMemCpyToGpu(f, addr hf[0], ne*n*sizeof(float))
      if rep mod 2 == 0:
        ex.pack(f)
        ex.start
      else:  # the messages first, then the stores into peers
        ex.pack(f, part = spMsg)
        ex.start(spMsg)
        ex.pack(f, part = spPeer)
        ex.start(spPeer)
      ex.wait
      let hr = host(ex.rbuf, ne*ex.nrecv)
      for e in o0..<o1:
        for mu in 0..<nd:
          for fb in 0..1:
            let x = int(if fb == 0: hl.neighborFwd[mu][e] else: hl.neighborBck[mu][e])
            for k in 0..<V:
              let j = if x < no: V*x + k else: int src[V*(x-no) + k]
              let y = lo.site(e, k, offs[2*mu + fb])
              for a in 0..<ne:
                let got = if j < 0: -1.0
                          elif j < n: hf[((j div V)*ne + a)*V + j mod V]
                          else: hr[int(ro[j-n]) + a*int(rs[j-n])]
                let want = float(8*y + a) + 0.5*float(rep)
                if got != want:
                  if result < 5:
                    echo "parity ", q, " site ", e, " lane ", k, " mu ", mu, " fb ", fb, ": ", got, " != ", want
                  result += 1
      if ex.sites:  # the lanes of the halo sites that copy sites of this rank
        let hp = haloSites(hm.gather, V)
        for d, j in src:
          if j >= 0 and j < n and hp[d] >= 0:
            for a in 0..<ne:
              if hr[int(ro[hp[d]]) + a*int(rs[hp[d]])] != hf[((j div V)*ne + a)*V + j mod V]: result += 1
      for q in 0..<ex.nrecv:
        if bl and not used[q]:
          for a in 0..<ne:
            if hr[int(ro[q]) + a*int(rs[q])] != 0.0: result += 1
      c.barrier  # the peers read their receive buffers before the next exchange
    ex.free
  gpuFree(f)
  c.allReduce(result)

proc checkBlocks(lo: auto): float =
  ## Mismatches of an exchange with blocks of messages that do not fill
  ## their blocks: 5 lanes from the next rank and 3 from the one before, in
  ## one message of 8 on 2 ranks, with real a of lane j at 4 lex(j) + a.
  const V = lo.V
  const ne = 2
  let n = lo.nSites
  let c = getDefaultComm()
  let nr = c.size
  let me = c.rank
  let z = newSeq[int32](lo.nDim)
  var hf = newSeq[float](ne*n)
  for j in 0..<n:
    for a in 0..<ne:
      hf[((j div V)*ne + a)*V + j mod V] = float(4*lo.site(j div V, j mod V, z) + a)
  let f = dev(ne*n)
  gpuMemCpyToGpu(f, addr hf[0], ne*n*sizeof(float))
  var rl: seq[RecvList]
  for j in 0..<5: rl.add RecvList(didx: int32 j, srank: int32((me + 1) mod nr), sidx: int32((3*j + 1) mod n))
  for j in 0..<3: rl.add RecvList(didx: int32(5 + j), srank: int32((me + nr - 1) mod nr), sidx: int32((7*j + 2) mod n))
  var want = rl  # a copy: the gather map sorts rl, and under refc a let shares it
  let gm = c.makeGatherMap(rl)
  let ex = newGpuHaloEx[float](gm, ne, n, V, c, blocks = true)
  ex.pack(f)
  ex.start
  ex.wait
  let hr = host(ex.rbuf, ne*ex.nrecv)
  let rp = recvPos(gm, V)
  var used = newSeq[bool](ex.nrecv)
  var x = newSeq[cint](lo.nDim)
  for k, d in gm.rdest:  # received lane k: element d of rl
    let p = int rp[k]
    used[p] = true
    lo.coord(x, int want[d].srank, int want[d].sidx)
    for a in 0..<ne:
      if hr[(p div V)*ne*V + a*V + p mod V] != float(4*lexIndex(x, lo.physGeom) + a): result += 1
  if nr > 1 and gm.rdest.len != 8: result += 1
  for p in 0..<ex.nrecv:
    if not used[p]:
      for a in 0..<ne:
        if hr[(p div V)*ne*V + a*V + p mod V] != 0.0: result += 1
  c.barrier
  ex.free
  gpuFree(f)
  c.allReduce(result)

# The kernels run in procs: the GPU backends emit their code, which at the
# top level, as in a test block, lands outside any function.

proc queued(): int =
  ## mismatches after three queued kernels, each reading the output of the
  ## one before, and a synchronous one after the wait
  let n = 1000
  let a = dev(n)
  let b = dev(n)
  onGpuQueue(n):
    for i in gpuRange(n): a[i] = float(i)
  onGpuQueue(n):
    for i in gpuRange(n): b[i] = 2.0*a[i] + 1.0
  onGpuQueue(n):
    for i in gpuRange(n): a[i] = b[i] - a[i]
  gpuWaitAsync()
  onGpu(n):
    for i in gpuRange(n): b[i] = a[i] - 1.0
  let h = host(b, n)
  for i in 0..<n:
    if h[i] != float(i): inc result
  gpuFree(a)
  gpuFree(b)

proc sums(): int =
  ## mismatches of sumFixed at the sizes where its levels change, with 1,
  ## 2 and 8 sums: exact sums of exactly representable terms, and rounded
  ## sums equal twice and near the host sum
  let hb = cast[ptr UncheckedArray[float]](gpuMallocHost(8*sumHost*sizeof(float)))
  for n0 in [0, 1, 15, 16, 17, 511, 512, 513, 8193]:
    for m0 in [1, 2, 8]:
      let n = n0  # the loop variables point into the host array, the kernels need values
      let m = m0
      let a = dev(m*n)
      let w = dev(m*(n div 15 + 16))
      onGpu(m*n):  # a[c n + i] = i + 1 + c/2
        for k in gpuRange(m*n):
          let c = k div n
          a[k] = float(k - c*n + 1) + 0.5*float(c)
      var r = newSeq[float](m)
      sumFixed(r, a, w, hb, m, n)
      var bad = 0
      for c in 0..<m:
        if r[c] != float(n*(n+1) div 2) + 0.5*float(c*n): inc bad
      onGpu(m*n):
        for k in gpuRange(m*n): a[k] = 1.0/float(k + 3)
      var r1, r2 = newSeq[float](m)
      sumFixed(r1, a, w, hb, m, n)
      sumFixed(r2, a, w, hb, m, n)
      for c in 0..<m:
        var t = 0.0
        for i in 0..<n: t += 1.0/float(c*n + i + 3)
        if r1[c] != r2[c] or abs(r1[c] - t) > 1e-12*t: inc bad
      if bad != 0: echo "sumFixed n ", n, " m ", m, ": ", r, " ", r1, " ", r2
      result += bad
      gpuFree(a)
      gpuFree(w)
  gpuFreeHost(hb)

proc gsums(): int =
  ## mismatches of gpuSum of 1, 2 and 8 exact sums
  for n in [0, 1, 15, 16, 17, 511, 512, 513, 8193, 16*8193 + 5]:
    let s1 = gpuSum(i, n, 1, [float(i + 1)])
    let s2 = gpuSum(i, n, 2, [float(i), 1.0])
    let s8 = gpuSum(i, n, 8):
      var v {.noInit.}: array[8, float]
      for c in 0..<8: v[c] = float(i + c)
      v
    var bad = 0
    if s1[0] != float(n*(n+1) div 2): inc bad
    if s2[0] != float(n*(n-1) div 2) or s2[1] != float(n): inc bad
    for c in 0..<8:
      if s8[c] != float(n*(n-1) div 2 + c*n): inc bad
    if bad != 0: echo "gpuSum n ", n, ": ", s1, " ", s2, " ", s8
    result += bad

template pow2(q: int): float =
  ## 2^q from its bits, q >= -1074
  (if q >= -1022: cast[float](uint64(1023 + q) shl 52) else: cast[float](1'u64 shl (q + 1074)))

template termK(i: int; seed: uint64; kb, qw: int): tuple[k: int64, q: int] =
  ## integers |k| < 2^(kb-1) and 0 <= q < qw from a hash of i
  var h = uint64(i)*0x9E3779B97F4A7C15'u64 + seed
  h = (h xor (h shr 30))*0xBF58476D1CE4E5B9'u64
  h = (h xor (h shr 27))*0x94D049BB133111EB'u64
  h = h xor (h shr 31)
  (k: ashr(cast[int64](h), 64 - kb), q: int((h and 0xffff'u64) mod uint64(qw)))

template term(i: int; seed: uint64; kb, q0, qw: int): float =
  ## k 2^(q0 + q), exact in a double: the host and every device get the same value
  block:
    let t = termK(i, seed, kb, qw)
    float(t.k)*pow2(q0 + t.q)

proc xsums(): int =
  ## mismatches of SumX reads against the sums of terms k 2^q, which integers
  ## give exactly: full fractions, many terms over several rows, the top and
  ## the bottom of the normal doubles, one and two kernels per read, overflow,
  ## subnormal terms, which count as zero, and reads without terms.
  ## kb + qw + log2(terms) <= 62 keeps sum k 2^q in an int64; q0 >= -1022
  ## keeps the terms and the sums normal, where a processor that flushes
  ## subnormals multiplies like one that does not.
  const cases = [(1, 53, 0, 1), (300, 53, 0, 1), (300, 53, -900, 2), (100000, 30, 20, 12),
                 (200000, 20, -300, 22), (70000, 24, 500, 20), (4097, 40, 900, 8),
                 (1000, 12, -1000, 40), (50000, 30, -1022, 10), (3000, 44, -1022, 1)]
  var x = newSumX(2, 400000)  # two kernels of 200000 terms between reads
  var seed = 11'u64
  var r: array[2, float]
  x.read(r)
  if r != [0.0, 0.0]: inc result
  for ci in 0..<cases.len:
    let (n, kb, q0, qw) = cases[ci]
    let (n1, kb1, q1, qw1) = cases[cases.len - 1 - ci]  # the second sum: another range
    for kernels in 1..2:
      var s: array[2, int64]
      for k in 0..<kernels:
        let sd = seed
        gpuSumX(x, i, max(n, n1)):
          [(if i < n: term(i, sd, kb, q0, qw) else: 0.0), (if i < n1: term(i, sd + 7, kb1, q1, qw1) else: 0.0)]
        for i in 0..<n:
          let t = termK(i, sd, kb, qw)
          s[0] += t.k shl t.q
        for i in 0..<n1:
          let t = termK(i, sd + 7, kb1, qw1)
          s[1] += t.k shl t.q
        seed += 13
      x.read(r)
      let want = [float(s[0])*pow2(q0), float(s[1])*pow2(q1)]
      if cast[array[2, uint64]](r) != cast[array[2, uint64]](want):
        inc result
        echo "SumX case ", ci, " kernels ", kernels, ": ", r, " ", want
      x.read(r)
      if r != [0.0, 0.0]: inc result
  gpuSumX(x, i, 4): [pow2(1023), -pow2(1023)]
  x.read(r)
  if r != [Inf, -Inf]:
    inc result
    echo "SumX overflow: ", r
  gpuSumX(x, i, 4): [pow2(-1023), (if i == 3: 3.0 else: -pow2(-1074))]
  x.read(r)
  if r != [0.0, 3.0]:
    inc result
    echo "SumX subnormal terms: ", r
  # kernels of one term add to slot 0: a word holds 2048 of the largest pieces
  let big = cast[float]((1075'u64 shl 52) or 0xF_FFFF_FFFF_FFFF'u64)  # 2^53 - 1
  for k in 0..<2048:
    gpuSumX(x, i, 1): [big, -big]
  x.read(r)
  if r != [2048.0*big, -2048.0*big]:
    inc result
    echo "SumX 2048 terms in a slot: ", r
  x.free

proc fmaRef[T](x, y, z: T; wide: static bool): T {.noinline.} =
  ## x y + z as fmadd of vectors rounds it: once where the C target has the
  ## instruction for vectors of that size, else as a product and a sum
  const has = when wide: "defined(__AVX512F__)" else: "defined(__FMA__)"
  const fma = when T is float32: "fmaf" else: "fma"
  {.emit: ["\n#if ", has, "\n", result, " = ", fma, "(", x, ", ", y, ", ", z, ");\n#else\n",
           result, " = ", x, "*", y, " + ", z, ";\n#endif\n"].}

proc fmas(T: typedesc; n: int): int =
  ## The lanes where fmadd on the element type of a kernel, vector times
  ## vector and number times vector, differs from x y + z of numbers
  ## rounded as often: once on one lane (libm) and where the C target has
  ## the instruction, else twice.
  const W = gpuLanes(T, 16)
  type E = gpuElem(T, W)
  template want(x, y, z: T): T =
    when W == 1: fmadd(x, y, z) else: fmaRef(x, y, z, W*sizeof(T) == 64)
  var sd = 1
  proc next(): T =
    sd = (sd*1103515245 + 12345) and 0x7fffffff
    T(sd mod 2001 - 1000)/T(997)
  for i in 0..<n:
    var x, y, z: array[W, T]
    for l in 0..<W:
      x[l] = next()
      y[l] = next()
      z[l] = next()
    template ld(v: untyped): E =
      when W == 1: v[0]
      else:
        var t {.noInit.}: E
        assign(t[], v)  # unaligned
        t
    let a = ld(x)
    let b = ld(y)
    let c = ld(z)
    var fv = fmadd(a, b, c)
    var gv = fmadd(x[0], b, c)
    let f = cast[ptr array[W, T]](addr fv)
    let g = cast[ptr array[W, T]](addr gv)
    for l in 0..<W:
      if f[l] != want(x[l], y[l], z[l]): inc result
      if g[l] != want(x[0], y[l], z[l]): inc result

suite "backend/accel":
  test "queued kernels run in order":
    check queued() == 0

  test "sumFixed":
    check sums() == 0

  test "gpuSum":
    check gsums() == 0

  test "SumX gives the exact sums":
    check xsums() == 0

  test "fmadd of SIMD vectors":
    check fmas(float, 1000) == 0
    check fmas(float32, 1000) == 0

  test "GpuHaloEx neighbors":
    for ll in [[4,4,4,8], [8,4,4,4], [4,8,8,8]]:
      let lo = latticeFromLocalLattice(ll, nRanks).newLayout
      echo "lattice ", lo.physGeom, "  ranks ", lo.rankGeom, "  lanes ", lo.innerGeom
      check checkHalo(lo, 3) == 0

  test "GpuHaloEx with blocks that the messages do not fill":
    let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout
    check checkBlocks(lo) == 0

# sumFixed with maxima: the components whose bit of mx is set.

proc maxima(): int =
  ## mismatches of sumFixed with sums and maxima of m components at the
  ## sizes where its levels change: values -(1 + (7919 i + 5 c) mod n),
  ## whose largest, -1, lies at another i for each c and n, for a maximum,
  ## and i + 1 + c/2 for a sum
  let hb = cast[ptr UncheckedArray[float]](gpuMallocHost(8*sumHost*sizeof(float)))
  for n0 in [1, 15, 16, 17, 511, 512, 513, 8193]:
    for (m0, mx0) in [(1, 1), (2, 2), (3, 5), (8, 0b1011_0010)]:
      let n = n0  # the loop variables point into the host array, the kernels need values
      let m = m0
      let mx = mx0
      let a = dev(m*n)
      let w = dev(m*(n div 15 + 16))
      onGpu(m*n):
        for k in gpuRange(m*n):
          let c = k div n
          let i = k - c*n
          if ((mx shr c) and 1) != 0: a[k] = -float(1 + (7919*i + 5*c) mod n)
          else: a[k] = float(i + 1) + 0.5*float(c)
      var r = newSeq[float](m)
      sumFixed(r, a, w, hb, m, n, mx)
      var bad = 0
      for c in 0..<m:
        let want = if ((mx shr c) and 1) != 0: -1.0 else: float(n*(n+1) div 2) + 0.5*float(c*n)
        if r[c] != want: inc bad
      if bad != 0: echo "sumFixed maxima n ", n, " m ", m, ": ", r
      result += bad
      gpuFree(a)
      gpuFree(w)
  gpuFreeHost(hb)

suite "sumFixed with maxima":
  test "sums and maxima of several components":
    check maxima() == 0

# The box of a rank in both forms, lanes (laneBox) and SIMD sites (siteBox,
# CPU backend), against the lattice sites behind its indices: those that an
# exchange of nfl fields of coordinates delivers, as the links of a box.

const nfl = 4

proc coordVal(x: openArray[int]; q, r: int): float =
  ## real r of field q at lattice site x
  if r < x.len: float(1000*(q+1) + 1 + x[r]) else: 0.0

proc boxCheck(lo: auto; sites: static bool): int =
  ## Errors of the box, its table, its classes, fill and the reverse
  ## exchange, against the coordinates of the box lanes: lane E < n is local
  ## lane E, lane E >= n holds the halo at E - n (receive position or lane of
  ## a halo site).
  const V = lo.V
  type
    ST = typeof(lo.ColorMatrix()[0])  # 18 reals a lane
    GT = gpuType(ST)
  let nd = lo.nDim
  let n = lo.nSites
  let c = lo.comm
  let me = lo.myrank
  var x, y = newSeq[int](nd)
  var hu = newSeq[float](nfl*18*n)  # the fields, [nfl][n div V][18][V]
  for q in 0..<nfl:
    for e in 0..<n:
      for d in 0..<nd: x[d] = lo.coords[d][e]
      for r in 0..<18: hu[q*18*n + (e div V)*18*V + r*V + e mod V] = coordVal(x, q, r)
  let u = dev(nfl*18*n)
  gpuMemCpyToGpu(u, addr hu[0], hu.len*sizeof(float))
  var hh: array[nfl, seq[float]]  # their halos in the layout of fields
  var hv = GpuHalos[V,GT](f: gpuFieldView(lo, ST, u))  # the fields with their halos, for kernels
  when sites:
    var w1 = newSeq[int](nd)
    for d in 0..<nd: w1[d] = 1
    let hl = lo.makeHaloLayout(w1, w1)
    var (b, hm, rev) = siteBox(hl)
    let nbo = b.nb  # outer sites of a box field
    var hq: array[nfl, Halo[typeof(lo), RawField[V,ST], ST]]
    for q in 0..<nfl:
      hq[q] = makeHalo(hl, RawField[V,ST](p: cast[ptr UncheckedArray[ST]](addr u[18*q*n])), ST)
      GC_ref(hq[q])  # hv reads its halo storage through a raw pointer until the end
      hq[q].update(hm, c)
      hv.h[q] = cast[ptr UncheckedArray[GT]](addr hq[q].halo[0])
    hv.nh = hl.nExt - hl.nOut
    b.fill(hv)  # the copies
    for q in 0..<nfl: hh[q] = host(cast[ptr UncheckedArray[float]](addr hq[q].halo[0]), 18*V*(hl.nExt - hl.nOut))
  else:
    var (b, gm, rev) = laneBox(lo)
    let nbo = b.nb div V
    var ex: array[nfl, GpuHaloEx[float]]
    for q in 0..<nfl:
      ex[q] = newGpuHaloEx[float](gm, 18, n, V, c, blocks = true)
      ex[q].pack(cast[ptr UncheckedArray[float]](addr u[18*q*n]))
      ex[q].start
      ex[q].wait
      hh[q] = host(ex[q].rbuf, 18*ex[q].nrecv)
      hv.h[q] = cast[ptr UncheckedArray[GT]](ex[q].rbuf)
    hv.nh = nbo - lo.nSitesOuter
  let nbl = V*nbo  # box lanes
  template val(q, e: int; r: int): float =
    (if e < n: hu[q*18*n + (e div V)*18*V + r*V + e mod V]
     else: hh[q][((e - n) div V)*18*V + r*V + (e - n) mod V])
  var xb = newSeq[seq[int]](nbl)  # coordinates of each box lane, none between the messages
  for e in 0..<nbl:
    if val(0, e, 0) != 0.0:
      var ok = true
      for d in 0..<nd:
        let v = val(0, e, d) - 1001.0
        ok = ok and v >= 0.0 and v < float lo.physGeom[d]
        if ok: x[d] = int v
      if not ok:  # not a coordinate: an error, the lane stays empty
        inc result
        continue
      xb[e] = x
      for q in 0..<nfl:
        for r in 0..<18:
          if val(q, e, r) != coordVal(x, q, r): inc result
  proc shift(x: seq[int]; mu, s: int): seq[int] =
    result = x
    if x.len > 0: result[mu] = (x[mu] + s + lo.physGeom[mu]) mod lo.physGeom[mu]
  proc inReach(y: seq[int]): bool =
    ## y within one step of the local range in every split direction
    for d in 0..<nd:
      if lo.rankGeom[d] > 1:
        let r = (y[d] - lo.coordmin[d] + lo.physGeom[d]) mod lo.physGeom[d]
        if r > lo.localGeom[d] and r != lo.physGeom[d] - 1: return false
    true
  proc rankOf(y: seq[int]): int = (if y.len == 0: -1 else: lo.rankIndex(y).rank)
  proc stays(x: seq[int]; mu, s: int): bool =
    ## lanes: x+s mu of box lane x in the box, by position -1..L in split directions
    if x.len == 0: return false
    if lo.rankGeom[mu] == 1: return true
    var p = (x[mu] - lo.coordmin[mu] + lo.physGeom[mu]) mod lo.physGeom[mu]
    if p == lo.physGeom[mu] - 1: p = -1
    p + s >= -1 and p + s <= lo.localGeom[mu]
  # the table: x+-mu of every box site, -1 where it leaves the box
  let t = host(b.t, 2*nd*b.nb)
  for e in 0..<b.nb:
    for mu in 0..<nd:
      for fb in 0..1:
        let j = int t[(fb*nd + mu)*b.nb + e]
        when sites:
          x.lexCoord(hl.lex[e], hl.outerExt)
          let inside = if fb == 0: x[mu] < hl.outerExt[mu] - 1 else: x[mu] > 0
          if inside != (j >= 0) or j != (if fb == 0: hl.nbrFwd(mu, e) else: hl.nbrBck(mu, e)): inc result
          if j >= 0:
            for k in 0..<V:
              if xb[V*j + k] != shift(xb[V*e + k], mu, 1 - 2*fb): inc result
        else:
          if xb[e].len == 0:
            if j != -1: inc result
          else:
            let y = shift(xb[e], mu, 1 - 2*fb)
            if stays(xb[e], mu, 1 - 2*fb) != (j >= 0) or (j >= 0 and xb[j] != y): inc result
  # SIMD sites: the classes of the halo sites, and the lanes of computing
  # halo sites that take their values from other lanes (mix): those whose
  # neighbors in reach the table does not give
  var kind = newSeq[int](b.nb)  # 1 computing halo site, 2 copy
  var mixed = newSeq[int](nbl)
  when sites:
    let od = host(b.ord, b.nc)
    let cp = host(b.cpy, 3*b.ncpy)
    let mx = host(b.mix, 2*b.nmix)
    let ow = host(b.own, b.nb)
    for i in 0..<hl.nOut:
      if od[i] != int32 i: inc result
    for k in hl.nOut..<b.nc:
      if od[k] < hl.nOut or kind[od[k]] != 0: inc result
      else: kind[od[k]] = 1
    for k in 0..<b.ncpy:
      let (d, s, p) = (int cp[3*k], int cp[3*k+1], int cp[3*k+2])
      if d < hl.nOut or kind[d] != 0 or (s >= hl.nOut and kind[s] != 1): inc result
      else:
        kind[d] = 2
        for l in 0..<V:
          if xb[V*d + l] != xb[V*s + (l xor p)]: inc result
    for i in hl.nOut..<hl.nExt:
      if kind[i] == 0: inc result
    for k in 0..<b.nmix:
      let (e, l) = (int mx[2*k], int mx[2*k+1])
      if kind[e div V] != 1 or xb[e] != xb[l] or (l >= n and kind[l div V] != 1): inc result
      inc mixed[e]
    for k in 0..<b.nmix:
      if mixed[mx[2*k+1]] != 0: inc result  # a source takes its value from a lane
    for e in n..<nbl:
      if kind[e div V] == 1:
        var full = true
        for mu in 0..<nd:
          for fb in 0..1:
            if stays(xb[e], mu, 1 - 2*fb) and t[(fb*nd + mu)*b.nb + e div V] < 0: full = false
        if mixed[e] != int(not full) or (rankOf(xb[e]) == me and full): inc result
    for i in 0..<b.nb:
      var m = false
      for k in 0..<V: m = m or rankOf(xb[V*i + k]) == me
      if (ow[i] != 0) != m or b.owns(SiteV[V](i)) != m: inc result
  # the lanes that compute sites of other ranks: each site in reach once
  var cnt = newSeq[int](lo.physVol)
  for e in n..<nbl:
    if xb[e].len > 0 and (not sites or (kind[e div V] == 1 and mixed[e] == 0)):
      if rankOf(xb[e]) == me: inc result
      else: inc cnt[lexIndex(xb[e], lo.physGeom)]
  for l in 0..<lo.physVol:
    x.lexCoord(l, lo.physGeom)
    if cnt[l] != int(inReach(x) and rankOf(x) != me): inc result
  # fill: a box field computed on ord, wrong in the lanes of mix and not
  # computed in copies, is right everywhere after it
  const nf = 3
  var hf = newSeq[float](nf*18*nbl)
  for q in 0..<nf:
    for e in 0..<nbl:
      if xb[e].len > 0:
        let i = e div V
        let v = if kind[i] == 2: -1.0 elif mixed[e] != 0: 0.0 else: 1.0
        for r in 0..<18:
          hf[((q*nbo + i)*18 + r)*V + e mod V] = if v == 1.0: coordVal(xb[e], q, r) else: v
  let bf = dev(nf*18*nbl)
  gpuMemCpyToGpu(bf, addr hf[0], hf.len*sizeof(float))
  b.fill(GpuFields[V,GT](f: gpuFieldView(lo, ST, bf), st: nbo), nf)
  let hg = host(bf, nf*18*nbl)
  for q in 0..<nf:
    for e in 0..<nbl:
      if xb[e].len > 0:
        for r in 0..<18:
          if hg[((q*nbo + e div V)*18 + r)*V + e mod V] != coordVal(xb[e], q, r): inc result
  # the reverse exchange: lane E of rev sends (me + 1)(1, 1 + x) to its owner
  var hc = newSeq[float](18*nbl)
  for s in rev:
    let e = int s.sidx
    if xb[e].len == 0:
      inc result
      continue
    for r in 0..nd:
      hc[((e div V)*18 + r)*V + e mod V] = float(me + 1)*(if r == 0: 1.0 else: float(1 + xb[e][r-1]))
  let cf = dev(18*nbl)
  gpuMemCpyToGpu(cf, addr hc[0], hc.len*sizeof(float))
  var sl = rev
  let gr = c.makeGatherMap(sl)
  let rx = newGpuHaloEx[float](gr, 18, nbl, V, c, blocks = true)
  rx.pack(cf)
  rx.start
  rx.wait
  let hr = host(rx.rbuf, 18*rx.nrecv)
  let rp = recvPos(gr, V)
  var acc = newSeq[float]((nd+1)*n)
  for k, l in gr.rdest:
    let p = int rp[k]
    for r in 0..nd: acc[int(l)*(nd+1) + r] += hr[(p div V)*18*V + r*V + p mod V]
  var m3 = 1
  for d in 0..<nd: m3 *= 3
  for l in 0..<n:  # the ranks whose box holds x: those of x + d, d in {-1, 0, 1}^nd
    for d in 0..<nd: x[d] = lo.coords[d][l]
    var rs: seq[int]
    for k in 0..<m3:
      var r = k
      for d in 0..<nd:
        y[d] = (x[d] + r mod 3 - 1 + lo.physGeom[d]) mod lo.physGeom[d]
        r = r div 3
      let rk = rankOf(y)
      if rk != me and rk notin rs: rs.add rk
    for r in 0..nd:
      var want = 0.0
      for rk in rs: want += float(rk + 1)*(if r == 0: 1.0 else: float(1 + x[r-1]))
      if acc[l*(nd+1) + r] != want: inc result
  c.barrier
  rx.free
  # kernels: the fields read through their views and their read views at
  # every box site; on ord, the values of field q at x+q, filled; on the
  # local sites, those at x-q
  const L = when sites: V else: 1
  let m = b.nb
  let rv = GpuFields[V,GT](f: gpuFieldView(lo, ST, bf), st: nbo)
  onGpu(m):
    for i in gpuRange(m):
      let e = SiteV[L](i)
      for q in 0..<nf: rv[q][e] := hv[q][e]
  let h1 = host(bf, nf*18*nbl)
  let hd = rd(hv)
  onGpu(m):
    for i in gpuRange(m):
      let e = SiteV[L](i)
      for q in 0..<nf: rv[q][e] := hd[q][e]
  if host(bf, nf*18*nbl) != h1: inc result
  forBox(b, nf, q, e):
    let f = b.nbrFwd(q, e)
    if f.valid: rv[q][e] := hv[q][f]
    else: rv[q][e] := 0
  b.fill(rv, nf)
  let h2 = host(bf, nf*18*nbl)
  let lf = dev(2*18*n)
  let lv = GpuFields[V,GT](f: gpuFieldView(lo, ST, lf), st: lo.nSitesOuter)
  forLocal(b, 2, q, e):
    lv[q][e] := hv[q][b.nbrBck(q, e)]
  let h3 = host(lf, 2*18*n)
  for q in 0..<nf:
    for e in 0..<nbl:
      if xb[e].len > 0:
        let o = ((q*nbo + e div V)*18)*V + e mod V
        let ol = ((q*lo.nSitesOuter + e div V)*18)*V + e mod V
        let y = shift(xb[e], q, 1)
        for r in 0..<18:
          if h1[o + r*V] != coordVal(xb[e], q, r): inc result
          if h2[o + r*V] != (if stays(xb[e], q, 1): coordVal(y, q, r) else: 0.0): inc result
          if e < n and q < 2 and h3[ol + r*V] != coordVal(shift(xb[e], q, -1), q, r): inc result
  c.barrier  # the peers read the halos
  when sites:
    for q in 0..<nfl: GC_unref(hq[q])
  else:
    for q in 0..<nfl: ex[q].free
  gpuFree(lf)
  gpuFree(cf)
  gpuFree(bf)
  gpuFree(u)
  b.free
  var r = float result
  c.allReduce(r)
  int r

proc gaugeHalos(lo: auto): int =
  ## Errors of the halo of GpuGauge's box after update, and after forceA,
  ## whose kernel exchanges the links itself, against the coordinates:
  ## direction mu at lattice site x holds coordVal(x, mu + 4 k) in round k.
  const V = lo.V
  const L = siteLanes(V)
  type
    ST = typeof(lo.ColorMatrix()[0])
    GT = gpuType(ST)
  let nd = lo.nDim
  let n = lo.nSites
  var g = newGpuGauge(lo)
  let b = g.box
  let nbo = when L == 1: b.nb div V else: b.nb
  let nbl = V*nbo
  let t = host(b.t, 2*nd*b.nb)
  let bf = dev(4*18*nbl)
  let rv = GpuFields[V,GT](f: gpuFieldView(lo, ST, bf), st: nbo)
  let p = g.newLinks
  var hg = lo.newGauge
  var x = newSeq[int](nd)
  for k in 0..1:
    for mu in 0..3:
      let f = cast[ptr UncheckedArray[float]](addr hg[mu][0])
      for e in 0..<n:
        for d in 0..<nd: x[d] = lo.coords[d][e]
        for r in 0..<18: f[(e div V)*18*V + r*V + e mod V] = coordVal(x, mu + 4*k, r)
    g.upload(g.u, hg)
    if k == 0: g.update
    else: g.forceA(GaugeActionCoeffs(plaq: 1.0), p, 0.0)
    let h = g.halos
    let m = b.nb
    onGpu(m):
      for i in gpuRange(m):
        let e = SiteV[L](i)
        for mu in 0..3: rv[mu][e] := h[mu][e]
    let hr = host(bf, 4*18*nbl)
    var xb = newSeq[seq[int]](nbl)
    for e in 0..<nbl:
      let o = (e div V)*18*V + e mod V
      if hr[o] != 0.0:
        for d in 0..<nd: x[d] = int(hr[o + d*V]) - 1001 - 4000*k
        xb[e] = x
        for mu in 0..3:
          for r in 0..<18:
            if hr[18*mu*nbl + o + r*V] != coordVal(x, mu + 4*k, r): inc result
    for e in 0..<n:
      for d in 0..<nd: x[d] = lo.coords[d][e]
      if xb[e] != x: inc result
    for e in 0..<b.nb:  # the neighbors that the table gives hold the neighbor sites
      for mu in 0..<nd:
        for fb in 0..1:
          let j = int t[(fb*nd + mu)*b.nb + e]
          if j >= 0:
            for l in 0..<L:  # the lanes of box site e
              let a = L*e + l
              if xb[a].len == 0: inc result
              else:
                var y = xb[a]
                y[mu] = (y[mu] + 1 - 2*fb + lo.physGeom[mu]) mod lo.physGeom[mu]
                if xb[L*j + l] != y: inc result
    when L > 1:  # update (Halo.update, then fill) fills every halo site
      for a in 0..<nbl:
        if xb[a].len == 0: inc result
    for e in 0..<b.n:  # reach 1 with corners from the local sites
      for mu in 0..<nd:
        for nu in 0..<nd:
          for fb in 0..3:
            if nu == mu: continue
            let j = int t[((fb and 1)*nd + mu)*b.nb + e]
            if j < 0 or t[((fb shr 1)*nd + nu)*b.nb + j] < 0: inc result
  getDefaultComm().barrier  # the peers read the halos
  gpuFree(p)
  gpuFree(bf)
  g.free
  var r = float result
  getDefaultComm().allReduce(r)
  int r

proc gaugeForce(lo: auto): array[2, float] =
  ## GpuGauge's actionA and forceA against those of gaugeAction on random
  ## links: relative differences of the action and |F - F_ref|^2/|F_ref|^2
  var g = lo.newGauge
  var r = lo.newRNGField(RngMilc6, 987654321)
  g.random r
  threads: g.projectSU
  var gg = newGpuGauge(lo)
  gg.upload(gg.u, g)
  let c = GaugeActionCoeffs(plaq: 5.4, adjplaq: -1.35)
  let a = c.actionA(g)
  result[0] = abs(gg.actionA(c) - a)/abs(a)
  var f = lo.newGauge
  var z = lo.newGauge
  var fg = lo.newGauge
  threads:
    for mu in 0..3: z[mu] := 0
  c.forceA(g, f)
  let p = gg.newLinks
  gg.upload(p, z)
  gg.forceA(c, p, -1.0)
  gg.download(fg, p)
  var d, n = 0.0
  threads:
    var dt, nt = 0.0
    for mu in 0..3:
      dt += norm2(fg[mu] - f[mu])
      nt += f[mu].norm2
    threadMaster:
      d = dt
      n = nt
  result[1] = d/n
  gpuFree(p)
  gg.free

proc boxOwners(lo: auto): int =
  ## forBox and forLocal of the box of lanes on the threads of this run: the
  ## groups of 16 lanes of a field (whole SIMD vectors) that two threads
  ## write, and the lanes visited other than once.  With nt threads a share
  ## of contiguous indices ends inside a group unless nt divides the number
  ## of sub-groups: the kernels run on the first sub-groups of the box, as
  ## many as nt does not divide (one thread has no boundary).
  var (b, gm, rev) = laneBox(lo)
  let nt = getMaxThreads()
  proc notDiv(k: int): int =
    result = k
    while nt > 1 and result mod nt == 0: dec result
  var s = b  # the first sub-groups of b, the same tables
  s.nc = notDiv(b.nc)
  s.n = min(b.n, 16*notDiv((b.n + 15) div 16))
  let nb = b.nb
  let od = host(b.ord, b.nc)
  let o = dev(3*nb)  # o[q nb + k]: 1 + the thread of lane k of field q
  let c = dev(3*nb)  # c[q nb + k]: its visits
  for np0 in [1, 3]:
    let np = np0  # the loop variable points into the array, the kernels need values
    for loc in [false, true]:
      let m = 3*nb
      onGpu(m):
        for i in gpuRange(m):
          o[i] = 0.0
          c[i] = 0.0
      if loc:
        forLocal(s, np, q, e):
          o[q*nb + e[]] = float(gpuThreadNum + 1)
          c[q*nb + e[]] += 1.0
      else:
        forBox(s, np, q, e):
          o[q*nb + e[]] = float(gpuThreadNum + 1)
          c[q*nb + e[]] += 1.0
      let ho = host(o, m)
      let hc = host(c, m)
      let (ng, nk) = if loc: ((s.n + 15) div 16, s.n) else: (s.nc, nb)
      var want = newSeq[float](nb)  # the visits of each lane
      for g in 0..<ng:
        for l in 0..<16:
          if 16*int(od[g]) + l < nk: want[16*int(od[g]) + l] = 1.0
      for q in 0..<np:
        for k in 0..<nb:
          if hc[q*nb + k] != want[k]: inc result
          let k0 = q*nb + 16*(k div 16)
          if want[k] != 0.0 and ho[q*nb + k] != ho[k0]: inc result
  gpuFree(o)
  gpuFree(c)
  b.free

proc laneGeom(nd: int): seq[int] =
  ## VLEN lanes, 2 per direction from the last direction down
  result = newSeq[int](nd)
  for d in 0..<nd: result[d] = 1
  var k = static(VLEN)
  var d = nd - 1
  while k > 1:
    result[d] = 2
    k = k div 2
    dec d

proc boxLayouts(nd: int): seq[Layout[VLEN]] =
  ## The layouts of the box tests on this rank count: VLEN lanes (laneGeom),
  ## local extent 4 in every direction but the first.  Where the first has
  ## no lanes it also takes local extent 3 split over 2 ranks and local
  ## extent 1 split over 4: an odd local extent in a split direction gives
  ## half the ranks an origin of odd parity.
  let ig = laneGeom(nd)
  let u = ig[0] == 1
  proc rgeom(a: openArray[(int, int)]): seq[int] =
    result = newSeq[int](nd)
    for d in 0..<nd: result[d] = 1
    for (d, n) in a: result[(d + nd) mod nd] = n
  template add(l0: int; rg: seq[int]) =
    var lat = newSeq[int](nd)
    for d in 0..<nd: lat[d] = (if d == 0: l0 else: 4)*rg[d]
    result.add newLayout(lat, VLEN, rg, ig)
  if nRanks == 1:
    add(4, rgeom([]))
  elif nRanks == 2:
    add(4, rgeom([(0, 2)]))
    add(4, rgeom([(-1, 2)]))
    if u: add(3, rgeom([(0, 2)]))
  elif nRanks == 3:
    add(4, rgeom([(-1, 3)]))
  elif nRanks == 4:
    add(4, rgeom([(0, 2), (1, 2)]))
    add(4, rgeom([(-1, 4)]))
    if u:
      add(3, rgeom([(0, 2), (-1, 2)]))
      add(1, rgeom([(0, 4)]))
  else:
    var ll = newSeq[int](nd)
    for d in 0..<nd: ll[d] = 4
    result.add newLayout(latticeFromLocalLattice(ll, nRanks), VLEN)

suite "the box of a rank (comms/halogpu)":
  test "the box of a rank":
    for nd in [4, 5]:
      for lo in boxLayouts(nd):
        echo "lattice ", lo.physGeom, "  ranks ", lo.rankGeom, "  lanes ", lo.innerGeom, "  origin ", lo.coordmin
        check boxCheck(lo, false) == 0
        when backendIsCpu and static(VLEN) > 1:  # siteBox takes SIMD sites
          check boxCheck(lo, true) == 0

  test "a box that would hold a site twice":
    if nRanks in [2, 4]:  # local extent 1 in direction 0, split over 2 ranks
      var rg = @[2, 1, 1, 1, 1]
      if nRanks == 4: rg[4] = 2
      let lo = newLayout(@[2, 4, 4, 4, 4*rg[4]], VLEN, rg, laneGeom(5))
      expect ValueError:
        discard laneBox(lo)
      when backendIsCpu and static(VLEN) > 1:
        let hl = lo.makeHaloLayout(@[1, 1, 1, 1, 1], @[1, 1, 1, 1, 1])
        expect ValueError:
          discard siteBox(hl)

  test "siteBox takes a HaloLayout of width 1 and SIMD sites":
    when backendIsCpu:
      when static(VLEN) > 1:
        let lo = boxLayouts(4)[0]
        expect ValueError:
          discard siteBox(lo.makeHaloLayout(@[2, 1, 1, 1], @[1, 1, 1, 1]))
        expect ValueError:
          discard siteBox(lo.makeHaloLayout(@[1, 1, 1, 1], @[0, 0, 0, 0]))
      let lo1 = newLayout(latticeFromLocalLattice(@[4, 4, 4, 4], nRanks), 1)
      check not compiles(siteBox(lo1.makeHaloLayout(@[1, 1, 1, 1], @[1, 1, 1, 1])))

  test "forBox and forLocal hand a host thread whole groups of 16 lanes":
    when backendIsCpu:
      check boxOwners(boxLayouts(4)[0]) == 0

  test "GpuGauge: SIMD sites of VLEN lanes":
    const W = when VLEN == 4: 8 else: 4  # lanes other than VLEN
    when siteLanes(W) > 1:
      let lo4 = newLayout(latticeFromLocalLattice(@[4, 4, 4, 4], nRanks), W)
      check not compiles(newGpuGauge(lo4))
      check compiles(newGpuGauge(boxLayouts(4)[0]))

  test "GpuGauge: the halo of its box":
    for lo in boxLayouts(4):
      check gaugeHalos(lo) == 0

  test "GpuGauge: action and force against gaugeAction":
    for lo in boxLayouts(4):
      let d = gaugeForce(lo)
      echo "lattice ", lo.physGeom, "  ranks ", lo.rankGeom, "  action ", d[0], "  force ", d[1]
      check d[0] <= 1e-12 and d[1] <= 1e-26

qexFinalize()
