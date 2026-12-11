import testutils
import qex
import backend/[accel, cgfield]
import base/metaUtils

# What a kernel body may name and how onGpu captures it (backend/expr).  The
# kernels launch inside procs: for code at the top level of a module Nim
# emits the pragmas of a device launch at file scope.

getOptimPragmas()
qexInit()

type
  Pt = object
    u, v: int
  Sc = object  # plain data without a toGpu: the launch copies it
    a, b: float
  Reals = ptr UncheckedArray[float]

const K = 3
var glob = 5.0  # copied into the launch

proc axpy(a, x, y: float; scale = 1.0): float = scale*(a*x + y)  # no mark: copied into device kernels
proc twice(x: float): float {.gpuInline.} = 2.0*x  # called

proc dev(n: int): Reals = cast[Reals](gpuMalloc(n*sizeof(float)))

proc host(p: Reals; n: int): seq[float] =
  ## the n reals at device address p
  result = newSeq[float](n)
  gpuMemCpyToCpu(addr result[0], p, n*sizeof(float))

proc names(n: int): int =
  ## b[i] = 2 a[i] + glob through a global, a constant, a named argument, a
  ## constructor and a field, with variables of the names of the argument
  ## and of the field: the elements of b that differ
  var a = newSeq[float](n)
  var b = newSeq[float](n)
  let scale = 3.0
  let u = 7
  let sc = Sc(a: 1.5, b: 0.5)
  for i in 0..<n: a[i] = float(i)
  onGpu(n):
    for i in gpuRange(n):
      let q = Pt(u: i, v: K)
      b[i] = axpy(1.0, twice(a[i]), glob, scale = 1.0) + float(q.v - K + q.u - i + u - 7) + scale - 3.0 + sc.a - 3.0*sc.b
  for i in 0..<n:
    if b[i] != 2.0*float(i) + 5.0: inc result

proc generic[V: static int; T](x: seq[T]; y: var seq[T]; s: T): int =
  ## y[i] = s x[i] + 0 + 1 + ... + (V-1) in a generic proc, the sum over the
  ## index of a macro: the elements of y that differ
  let n = x.len
  onGpu(n):
    for i in gpuRange(n):
      var t = T(0)
      forStatic c, 0, V-1:
        t += T(c)
      y[i] = s*x[i] + t
  for i in 0..<n:
    if y[i] != s*x[i] + T((V*(V-1)) div 2): inc result

proc nested[V: static int; T](y: var seq[T]): int =
  ## A kernel in a template of a generic proc, with a template of its own
  ## that loops with forStatic, as the hops of stagGpu: the elements of y
  ## that are not 0 + 1 + ... + (V-1)
  let n = y.len
  template kern(K: static int) =
    onGpu(n):
      template tot(r: untyped) =
        forStatic c, 0, K-1: r += T(c)
      for i in gpuRange(n):
        var t = T(0)
        tot(t)
        y[i] = t
  kern(V)
  for i in 0..<n:
    if y[i] != T((V*(V-1)) div 2): inc result

proc wide(n: int): int =
  ## a loop over twice the indices of the launch count: the elements of p
  ## that are not their index
  let p = dev(2*n)
  onGpu(n):
    for i in gpuRange(2*n): p[i] = float(i)
  let h = host(p, 2*n)
  for i in 0..<2*n:
    if h[i] != float(i): inc result
  gpuFree(p)

proc cases(n: int): int =
  ## A kernel that names a constant W and a seq w, whose names Nim tells
  ## apart by the case of the first letter only: the elements of w that are
  ## not 3 i
  const W = 3
  var w = newSeq[float](n)
  onGpu(n):
    for i in gpuRange(n): w[i] = float(W*i)
  for i in 0..<n:
    if w[i] != float(3*i): inc result

template fill(f: untyped; n: int; v: float) =
  ## a kernel in a template, on the caller's variable
  onGpu(n):
    for i in gpuRange(n): f[i] = v

proc inTemplate(n: int): int =
  var z = newSeq[float](n)
  fill(z, n, 4.0)
  for i in 0..<n:
    if z[i] != 4.0: inc result

proc outside(n: int): int =
  ## Device pointers named by a template outside the body, one of them by
  ## the body as well: the elements of p that are not 3.
  let p = dev(n)
  let q = dev(n)
  template pq(i: untyped): untyped = p[i] + q[i]
  onGpu(n):
    for i in gpuRange(n):
      p[i] = 1.0
      q[i] = 2.0
  onGpu(n):
    for i in gpuRange(n): p[i] = pq(i)
  let h = host(p, n)
  for i in 0..<n:
    if h[i] != 3.0: inc result
  gpuFree(p)
  gpuFree(q)

proc owned(n: int): int =
  ## A name the body declares is its own: the host seq x is no part of the
  ## kernel y[i] = x with x = i.
  var x = newSeq[float](n)
  var y = newSeq[float](n)
  for i in 0..<n: x[i] = -1.0
  onGpu(n):
    for i in gpuRange(n):
      let x = float(i)
      y[i] = x
  for i in 0..<n:
    if y[i] != float(i) or x[i] != -1.0: inc result

proc inThreads(n: int): int =
  ## every thread of a threads block calls onGpu on a device array
  let p = dev(n)
  threads:
    onGpu(n):
      for i in gpuRange(n): p[i] = float(i)
  let h = host(p, n)
  for i in 0..<n:
    if h[i] != float(i): inc result
  gpuFree(p)

proc fields(lo: Layout): float =
  ## |b|^2, over all ranks, after b[s] = 2 a[s] on the sites of a field of
  ## ones
  var a = lo.ColorVector()
  var b = lo.ColorVector()
  threads:
    a := 1.0
    b := 0.0
  onGpu(lo):
    for s in gpuSites(b):
      b[s] := 2.0*a[s]
  var r: float
  threads:
    let t = b.norm2
    threadSingle: r = t
  r

proc fieldCode(lo: Layout): float =
  ## |r - s|^2/|s|^2 of the same field code in a kernel (r) and in a threads
  ## block (s): statements on fields and subsets, loops over a field and over
  ## a subset
  var rng = lo.newRNGField(RngMilc6, 4321)
  var a = lo.ColorVector()
  var b = lo.ColorVector()
  var m = lo.ColorMatrix()
  var r = lo.ColorVector()
  var s = lo.ColorVector()
  a.gaussian rng
  b.gaussian rng
  m.gaussian rng
  onGpu(lo):
    r := 2.0*a + b
    r += m*a
    r -= m.adj*b
    r.odd := 0.5*r
    for e in r.even:
      r[e] := r[e] - a[e]
    for e in r:
      r[e] *= 3.0
  threads:
    s := 2.0*a + b
    s += m*a
    s -= m.adj*b
    threadBarrier()
    s.odd := 0.5*s
    threadBarrier()
    for e in s.even:
      s[e] := s[e] - a[e]
    threadBarrier()
    for e in s:
      s[e] *= 3.0
  var d, n: float
  threads:
    let x = norm2(r - s)
    let y = s.norm2
    threadSingle:
      d = x
      n = y
  d/n

proc fieldView(lo: Layout): float =
  ## |r - 2 a|^2/|a|^2 for a field view of device memory: a copied in, the
  ## view doubled, r copied out
  var rng = lo.newRNGField(RngMilc6, 1234)
  var a = lo.ColorVector()
  var r = lo.ColorVector()
  a.gaussian rng
  let bytes = lo.nSitesOuter*sizeof(a[0])
  let p = gpuMalloc(bytes)
  gpuMemCpyToGpu(p, addr a[0], bytes)
  let v = gpuFieldView(lo, typeof(a[0]), p)
  onGpu(lo):
    v := 2.0*v
  gpuMemCpyToCpu(addr r[0], p, bytes)
  gpuFree(p)
  var d, n: float
  threads:
    let x = norm2(r - 2.0*a)
    let y = a.norm2
    threadSingle:
      d = x
      n = y
  d/n

proc siteOps(lo: Layout): array[3, float] =
  ## differences between a kernel and a threads block with QEX's operators
  ## of the site types: u = expAH(t p) u, f = TAH(u h^+) (|a - b|^2/|b|^2),
  ## and the sum of Re tr(u h^+) of this rank through a GpuSum (relative)
  var rng = lo.newRNGField(RngMilc6, 2345)
  var h = lo.ColorMatrix()
  var p = lo.ColorMatrix()
  var u, f, v, g = lo.ColorMatrix()
  h.gaussian rng
  u.gaussian rng
  threads:
    for e in p: p[e].projectTAH(h[e])
    for e in u: u[e] := expAH(p[e])
    v := u
  let t = 0.3
  var gs = newGpuSum[float](lo.nSites)
  onGpu(lo):
    for e in u:
      u[e] := expAH(t*p[e]) * u[e]
    for e in f:
      f[e].projectTAH(u[e] * h[e].adj)
    var s = 0.0
    for e in u: s += simdSum(redot(u[e], h[e]))
    gs.reduce s
  let sk = gs.value
  gs.free
  var r: array[5, float]
  threads:
    for e in v:
      v[e] := expAH(t*p[e]) * v[e]
    for e in g:
      g[e].projectTAH(v[e] * h[e].adj)
    var s = 0.0
    for e in v: s += simdSum(redot(v[e], h[e]))
    threadSum(s)
    let a = norm2(u - v)
    let b = v.norm2
    let c = norm2(f - g)
    let d = g.norm2
    threadSingle: r = [a, b, c, d, s]
  [r[0]/r[1], r[2]/r[3], abs(sk - r[4])/abs(r[4])]  # the sums of this rank

proc fieldSums(lo: Layout): array[3, float] =
  ## |x|^2, |x.odd|^2 and Re (x, y) of field views against those of the
  ## fields (relative differences)
  var rng = lo.newRNGField(RngMilc6, 3456)
  var a = lo.ColorVector()
  var b = lo.ColorVector()
  a.gaussian rng
  b.gaussian rng
  let x = toGpu(a)
  let y = toGpu(b)
  let n = [x.norm2, x.odd.norm2, redot(x, y)]
  var m: array[3, float]
  threads:
    let u = a.norm2
    let v = a.odd.norm2
    let w = redot(a, b)
    threadSingle: m = [u, v, w]
  for i in 0..2: result[i] = abs(n[i] - m[i])/abs(m[i])

proc scaleBy(x: auto; a: float) =
  ## a share of a loop in a proc that a kernel calls; inlineProcs copies it
  ## into device kernels
  for e in x: x[e] *= a

proc fieldParts(lo: Layout): float =
  ## |r - s|^2/|s|^2 and the same for the fields of two seqs, kernel (r, fr)
  ## against threads block (s, fs): zero, negation, a proc that takes a
  ## share, loops over the fields of a seq
  var rng = lo.newRNGField(RngMilc6, 5678)
  var a = lo.ColorVector()
  var b = lo.ColorVector()
  a.gaussian rng
  b.gaussian rng
  var r = lo.ColorVector()
  var s = lo.ColorVector()
  var fr = @[lo.ColorVector(), lo.ColorVector()]
  var fs = @[lo.ColorVector(), lo.ColorVector()]
  onGpu(lo):
    r := 0
    r -= a
    r += -b
    scaleBy(r, 3.0)
    for k in 0..1:
      for e in fr[k]: fr[k][e] := float(k+1)*a[e]
  threads:
    s := 0
    s -= a
    s += -b
    for e in s: s[e] *= 3.0
    for k in 0..1:
      for e in fs[k]: fs[k][e] := float(k+1)*a[e]
  var d, n: float
  threads:
    var x = norm2(r - s)
    var y = s.norm2
    for k in 0..1:
      x += norm2(fr[k] - fs[k])
      y += fs[k].norm2
    threadSingle:
      d = x
      n = y
  d/n

proc total(n: int): float =
  ## the sum of 0..n-1 through a GpuSum
  var a = newSeq[float](n)
  for i in 0..<n: a[i] = float(i)
  var gs = newGpuSum[float](n)
  onGpu(n):
    var r = 0.0
    for i in gpuRange(n): r += a[i]
    gs.reduce r
  gs.value

proc queue(n: int): int =
  ## three queued kernels on a device array and one wait, the second
  ## reading an array (with OpenMP offload a kernel that completes at its
  ## launch, after the queue): the elements that are not 2 i + 1
  let p = dev(n)
  let c = [2.0, 1.0]
  onGpuQueue(n):
    for i in gpuRange(n): p[i] = float(i)
  onGpuQueue(n):
    for i in gpuRange(n): p[i] = c[0]*p[i]
  onGpuQueue(n):
    for i in gpuRange(n): p[i] = p[i] + c[1]
  gpuWaitAsync()
  let h = host(p, n)
  for i in 0..<n:
    if h[i] != 2.0*float(i) + 1.0: inc result
  gpuFree(p)

proc queueInThreads(n: int): int =
  ## every thread of a threads block queues two kernels, the second reading
  ## what the other threads wrote in the first: the elements that are not
  ## 2 (n - 1 - i)
  let p = dev(n)
  let q = dev(n)
  threads:
    onGpuQueue(n):
      for i in gpuRange(n): p[i] = float(i)
    onGpuQueue(n):
      for i in gpuRange(n): q[i] = 2.0*p[n-1-i]
    gpuWaitAsync()
  let h = host(q, n)
  for i in 0..<n:
    if h[i] != 2.0*float(n-1-i): inc result
  gpuFree(p)
  gpuFree(q)

proc queueSeq(): bool =
  ## whether a queued kernel on a seq, which is copied back, compiles
  var a = newSeq[float](4)
  compiles((block:
    onGpuQueue(4):
      for i in gpuRange(4): a[i] = 1.0))

proc noDevice(s: string): bool =
  ## whether a kernel on a string, which has no device form, compiles
  compiles((block:
    onGpu(4):
      for i in gpuRange(4): discard s.len))

let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout

suite "onGpu captures":
  test "globals, constants, named arguments, constructors, plain data":
    check names(1000) == 0

  test "a kernel in a generic proc with a static parameter":
    var x = newSeq[float32](100)
    var y = newSeq[float32](100)
    for i in 0..<x.len: x[i] = float32(i)
    check generic[4, float32](x, y, 3'f32) == 0
    var xd = newSeq[float](100)
    var yd = newSeq[float](100)
    for i in 0..<xd.len: xd[i] = float(i)
    check generic[2, float](xd, yd, 0.5) == 0

  test "a body template with forStatic in a template of a generic proc":
    var y = newSeq[float](100)
    check nested[5, float](y) == 0

  test "a loop over more indices than threads":
    check wide(1000) == 0

  test "names that differ in the case of the first letter":
    check cases(1000) == 0

  test "a kernel in a template":
    check inTemplate(1000) == 0

  test "device pointers of a template outside the body":
    check outside(1000) == 0

  test "a name the body declares":
    check owned(1000) == 0

  test "a kernel in a threads block":
    check inThreads(1000) == 0

  test "fields":
    check fields(lo) == 4.0*3.0*float(lo.physVol)

  test "field code as in a threads block":
    let d = fieldCode(lo)
    when backendIsGpu or not gpuSimd: check d <= 1e-28
    else: check d == 0.0

  test "field code in a proc and over the fields of a seq":
    let d = fieldParts(lo)
    when backendIsGpu: check d <= 1e-28
    else: check d == 0.0

  test "QEX operators of the site types":
    let d = siteOps(lo)
    # on lanes expAH scales by the norm of the lane, on SIMD vectors by the
    # largest norm of the lanes
    when backendIsGpu or not gpuSimd: check d[0] <= 1e-28 and d[1] <= 1e-28
    else: check d[0] == 0.0 and d[1] == 0.0
    check d[2] <= 1e-13

  test "sums of field views":
    let d = fieldSums(lo)
    check d[0] <= 1e-14 and d[1] <= 1e-14 and d[2] <= 1e-13

  test "a field view of device memory":
    check fieldView(lo) == 0.0

  test "a sum":
    check total(1000) == 499500.0

  test "a host variable without a device form stops the compile":
    check not noDevice("abc")

  test "queued kernels":
    check queue(1000) == 0

  test "queued kernels in a threads block":
    var bad = 0
    for r in 0..<100: bad += queueInThreads(1000)
    check bad == 0

  test "a queued kernel on a variable that is copied back stops the compile":
    check not queueSeq()

# The threads of a kernel own the sites of a field in loops over the field
# and over its subsets (backend/cgfield).

proc ownership[V: static int](lo: Layout[V]; n, ne, a, b: int): int =
  ## A field view of n outer sites, the first ne even, without storage (the
  ## loops read no site).  One kernel loops over the field, its even, odd
  ## and all sites, and the outer sites a..<b, and records the thread of
  ## each index it visits and the visits of each thread.  The result counts
  ## the loops with more or fewer visits than indices and the indices that
  ## a loop does not visit, visits outside its range, or gives another
  ## thread than the loop over the field.
  const L = (when backendIsGpu or not gpuSimd: V else: 1)  # indices per outer site
  var x: GpuField[V, float]
  x.d.n = n
  x.d.ne = ne
  let m = n*L
  let nt = max(m, getMaxThreads())  # at least the threads of the kernel
  let o = dev(5*m)   # o[q m + k]: 1 + the thread of index k in loop q, 0 for none
  let c = dev(5*nt)  # c[q nt + t]: the visits of thread t in loop q
  onGpu(5*nt):
    for i in gpuRange(5*nt):
      c[i] = 0.0
      if i < 5*m: o[i] = 0.0
  onGpu(m):
    template visit(s: untyped; q: int) =
      for e in items(s):
        o[q*m + e[]] = float(gpuThreadNum + 1)
        c[q*nt + gpuThreadNum] += 1.0
    visit(x, 0)
    visit(x.even, 1)
    visit(x.odd, 2)
    visit(x.all, 3)
    visit(GpuSubField[V, float](f: x, lo: a, hi: b), 4)
  let ho = host(o, 5*m)
  let hc = host(c, 5*nt)
  for q, (r0, r1) in [(0, n), (0, ne), (ne, n), (0, n), (a, b)]:
    var v = 0.0
    for t in 0..<nt: v += hc[q*nt + t]
    if v != float((r1 - r0)*L): inc result
    for k in 0..<m:
      let w = ho[q*m + k]
      if (k >= r0*L and k < r1*L) != (w != 0.0) or (w != 0.0 and w != ho[k]): inc result
  gpuFree(o)
  gpuFree(c)

suite "loops over a field and its subsets":
  test "every index has one thread, the same in every loop":
    # a layout; no even sites; only even sites; a and b inside chunks;
    # threads without sites
    for s in [(lo.nSitesOuter, lo.nEvenOuter, 1, lo.nSitesOuter - 1), (100, 50, 0, 100),
              (100, 0, 7, 93), (100, 100, 7, 93), (1000, 500, 21, 979), (37, 19, 2, 35),
              (5, 3, 1, 4)]:
      check ownership(lo, s[0], s[1], s[2], s[3]) == 0

# Reductions with a sum or a maximum per component (GpuSum, siteRed).

proc reds(lo: Layout): array[4, float] =
  ## the sums of |a|^2 and |a|^4 and the largest |a|^2 over the sites of a
  ## field view and the ranks (siteRed) against threads code: relative
  ## differences; and |y - 2 a|^2 for y = 2 a written by the same kernel
  var rng = lo.newRNGField(RngMilc6, 4321)
  var a = lo.ColorMatrix()
  var b = lo.ColorMatrix()
  a.gaussian rng
  let x = toGpu(a)
  let y = toGpu(b)
  let k = siteRed(x, e, [roSum, roSum, roMax]):
    y[e] := 2.0*x[e]
    let q = norm2(x[e])
    [simdSum(q), simdSum(q*q), simdMax(q)]
  result[3] = siteRed(y, e, [roSum], [simdSum(norm2(y[e] - 2.0*x[e]))])[0]
  var h: array[3, float]
  threads:
    var s2, s4, mx = 0.0  # mx: |a|^2 >= 0
    for e in a:
      let q = norm2(a[e])
      s2 += simdSum(q)
      s4 += simdSum(q*q)
      mx = max(mx, simdMax(q))
    threadRankSum(s2)
    threadRankSum(s4)
    threadRankMax(mx)
    threadSingle: h = [s2, s4, mx]
  for i in 0..2: result[i] = abs(k[i] - h[i])/h[i]

proc redFewHost(a: auto): array[2, float] =
  ## the largest and the sum of -|a|^2 over the first 3 outer sites and the
  ## ranks, on the host: SIMD code outside of the proc that launches the
  ## kernel, which icx (OpenMP offload) compiles for the device as well
  var mx = simdMax(-norm2(a[0]))
  var sm = 0.0
  for i in 0..<3:
    let q = -norm2(a[i])
    mx = max(mx, simdMax(q))
    sm += simdSum(q)
  getDefaultComm().allReduceMax(mx)
  getDefaultComm().allReduce(sm)
  [mx, sm]

proc redFew(lo: Layout): array[2, float] =
  ## the largest and the sum of -|a|^2 over the first 3 outer sites of a
  ## field view and the ranks (siteRed), fewer sites than host threads,
  ## against host values: relative differences
  var rng = lo.newRNGField(RngMilc6, 6789)
  var a = lo.ColorMatrix()
  a.gaussian rng
  let x = toGpu(a)
  type S = typeof(x.even)
  let s = S(f: x, lo: 0, hi: 3)
  let k = siteRed(s, e, [roMax, roSum]):
    let q = -norm2(x[e])
    [simdMax(q), simdSum(q)]
  let h = redFewHost(a)
  [abs(k[0] - h[0])/abs(h[0]), abs(k[1] - h[1])/abs(h[1])]

proc norm2S(lo: Layout): float =
  ## |a|^2 of a single precision field view against threads code: the
  ## relative difference
  var rng = lo.newRNGField(RngMilc6, 5432)
  var a = lo.ColorVectorS()
  a.gaussian rng
  let k = toGpu(a).norm2
  var h: float
  threads:
    let t = a.norm2
    threadSingle: h = t
  abs(k - h)/h

proc redRange(n: int): array[2, float] =
  ## the sum and the largest of -(i + 1) over i < n through a GpuSum of a
  ## kernel; the threads without an index hand no value
  var gs = newGpuSum[array[2, float]](n, [roSum, roMax])
  onGpu(n):
    var r: array[2, float]
    var has = false
    for i in gpuRange(n):
      let v = -float(i + 1)
      r[0] += v
      if not has or v > r[1]: r[1] = v
      has = true
    gs.reduce(r, has)
  result = gs.value
  gs.free

proc redEmpty(lo: Layout): array[5, float] =
  ## four sums over a subset without sites, the first reduction of four
  ## values in this program, and |x|^2 of that subset: zeros
  var a = lo.ColorVector()
  a := 1
  let x = toGpu(a)
  type S = typeof(x.even)
  let s = S(f: x, lo: 0, hi: 0)
  let k = siteRed(s, e, [roSum, roSum, roSum, roSum]):
    let q = simdSum(norm2(x[e]))
    [q, q, q, q]
  [k[0], k[1], k[2], k[3], s.norm2]

proc redPart(n, m: int): GpuSum[float] =
  ## the largest of -(i + 1) over i < m from a kernel of n > m threads,
  ## m also below the host threads; the threads without an index hand no
  ## value
  result = newGpuSum[float](n, [roMax])
  let gs = result
  onGpu(n):
    var r = 0.0
    var has = false
    for i in gpuRange(m):
      let v = -float(i + 1)
      if not has or v > r: r = v
      has = true
    gs.reduce(r, has)

suite "reductions":
  # The maxima are |a|^2 of one site.  Lane by lane (devices, -d:gpuSimd=false)
  # fast math contracts its products otherwise than the SIMD threads code does.
  test "sums and a maximum over the sites of a field view":
    let d = reds(lo)
    when backendIsGpu or not gpuSimd: check d[0] <= 1e-13 and d[1] <= 1e-13 and d[2] <= 1e-13 and d[3] == 0.0
    else: check d[0] <= 1e-13 and d[1] <= 1e-13 and d[2] == 0.0 and d[3] == 0.0

  test "a maximum over fewer sites than threads":
    let d = redFew(lo)
    when backendIsGpu or not gpuSimd: check d[0] <= 1e-13 and d[1] <= 1e-13
    else: check d[0] == 0.0 and d[1] <= 1e-13

  test "|x|^2 of a single precision field view":
    check norm2S(lo) <= 1e-6

  test "a sum and a maximum of a kernel, threads without a value":
    check redRange(3) == [-6.0, -1.0]
    check redRange(1000) == [-500500.0, -1.0]

  test "sums over a subset without sites":
    check redEmpty(lo) == [0.0, 0.0, 0.0, 0.0, 0.0]

  test "a maximum of a kernel whose threads partly have no index":
    # the CPU backend skips the host threads without a value; a device
    # combines every thread, and its value would stop the program
    let gs = redPart(64, 3)
    when backendIsGpu: check gs.missing
    else: check gs.value == -1.0
    gs.free

proc projections(lo: Layout): array[3, float] =
  ## |a - b|^2/|b|^2 of projectU, projectUderiv(r, u, x, c) and
  ## projectUderiv(r, x, c) in a kernel (a) and in a threads block (b).
  ## Devices copy their bodies into the kernel.  The var arguments are
  ## values: projectUderiv(r, x, c) declares `var u: type(r)`.
  var rng = lo.newRNGField(RngMilc6, 6789)
  var x, c, u, d, e, v, f, g = lo.ColorMatrix()
  x.gaussian rng
  c.gaussian rng
  onGpu(lo):
    for s in x:
      var r {.noInit.}, q {.noInit.}: evalType(x[s])
      r.projectU x[s]
      u[s] := r
      q.projectUderiv(r, x[s], c[s])
      d[s] := q
      q.projectUderiv(x[s], c[s])
      e[s] := q
  threads:
    for s in x:
      var r {.noInit.}, q {.noInit.}: evalType(x[s])
      r.projectU x[s]
      v[s] := r
      q.projectUderiv(r, x[s], c[s])
      f[s] := q
      q.projectUderiv(x[s], c[s])
      g[s] := q
  var n: array[6, float]
  threads:
    let t = [norm2(u - v), v.norm2, norm2(d - f), f.norm2, norm2(e - g), g.norm2]
    threadSingle: n = t
  [n[0]/n[1], n[2]/n[3], n[4]/n[5]]

suite "QEX maths in kernels":
  test "projectU and projectUderiv":
    let d = projections(lo)
    # lanes call scalar acos, cos and sin; the inverse and the Sylvester
    # solve of the derivative raise their rounding
    when backendIsGpu or not gpuSimd: check d[0] <= 1e-24 and d[1] <= 1e-20 and d[2] <= 1e-20
    else: check d == [0.0, 0.0, 0.0]

# Read views (backend/cgfield): products through them against threads code.

proc readViews(lo: Layout): array[2, float] =
  ## |r - t|^2/|t|^2 and |s - t|^2/|t|^2 of products of three fields of one
  ## allocation through read views (r) and through the views themselves
  ## (s), against the same statement on host fields in a threads block (t)
  var rng = lo.newRNGField(RngMilc6, 6789)
  var g = @[lo.ColorMatrix(), lo.ColorMatrix(), lo.ColorMatrix()]
  type ST = typeof(g[0][0])
  let no = lo.nSitesOuter
  let bytes = no*sizeof(ST)
  let p = gpuMalloc(3*bytes)
  for q in 0..2:
    g[q].gaussian rng
    gpuMemCpyToGpu(cast[pointer](cast[int](p) + q*bytes), addr g[q][0], bytes)
  let x = GpuFields[lo.V, gpuType(ST)](f: gpuFieldView(lo, ST, p), st: no)
  let y = rd(x)
  var r = lo.ColorMatrix()
  var s = lo.ColorMatrix()
  var t = lo.ColorMatrix()
  onGpu(lo):
    for e in r:
      r[e] := y[0][e] * y[1][e].adj * y[2][e] + y[1][e]
    for e in s:
      s[e] := x[0][e] * x[1][e].adj * x[2][e] + x[1][e]
  threads:
    for e in t:
      t[e] := g[0][e] * g[1][e].adj * g[2][e] + g[1][e]
  gpuFree(p)
  var d: array[3, float]
  threads:
    let a = norm2(r - t)
    let b = norm2(s - t)
    let c = t.norm2
    threadSingle: d = [a, b, c]
  [d[0]/d[2], d[1]/d[2]]

suite "views":
  test "products through read views of fields of one allocation":
    let d = readViews(lo)
    when backendIsGpu or not gpuSimd: check d[0] <= 1e-28 and d[1] <= 1e-28
    else: check d[0] == 0.0 and d[1] == 0.0

qexFinalize()
