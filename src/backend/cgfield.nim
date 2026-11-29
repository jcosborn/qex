import qex
import backend/[accel,cpugpu]
export accel  # norm2, redot and siteRed capture a GpuSum: its toGpu must be visible where they are instantiated
import strutils

type
  GpuFieldData*[V:static int, T] = object
    n*: int   # outer sites
    ne*: int  # even outer sites, which come first
    p*: ptr UncheckedArray[T]
  GpuFieldObj*[V:static int, T] = object
    d*: GpuFieldData[V,T]
    pgm*: ptr GpuMem
  GpuField*[V:static int, T] = GpuFieldObj[V,T]
  GpuSubField*[V:static int, T] = object
    ## the outer sites lo..<hi of a field: x.even, x.odd, x.all
    f*: GpuField[V,T]
    lo*, hi*: int
  GpuFieldExpr*[OP:static string, A] = object
    ## an expression of fields and numbers in a kernel, evaluated at a site
    args*: A
  SomeGpuField* = GpuField | GpuSubField | GpuFieldExpr
  GpuFields*[V:static int, T] = object
    ## fields of one allocation: field q lies st outer sites after field 0,
    ## so that a kernel computes the view of a run time q from one pointer
    f*: GpuField[V,T]  # field 0
    st*: int
template n*(x: GpuField): auto = x.d.n
template p*(x: GpuField): auto = x.d.p

# The views compute their pointers from integers: with `addr x.f.d.p[i]` Nim
# would copy the operands before x[q][e] in a call, whole sites, as it takes
# an address as a possible write and keeps the order of evaluation.

template `[]`*[V:static int, T](x: GpuFields[V,T]; q: int): GpuField[V,T] =
  ## the view of field q
  GpuField[V,T](d: GpuFieldData[V,T](n: x.f.d.n, ne: x.f.d.ne,
    p: cast[ptr UncheckedArray[T]](cast[int](x.f.d.p) + q*x.st*sizeof(T))))

proc gpuFlagsExcl*(x: Field, f: set[gmFlags]) =
  gpuMemFlagsExcl(addr x[0], f)
proc gpuFlagsIncl*(x: Field, f: set[gmFlags]) =
  gpuMemFlagsIncl(addr x[0], f)

proc bytes*[T:GpuField](x: T): int = x.n * sizeof(T.T)

# A device kernel reads a site lane by lane, also with V = 1: there the
# element type of the view is gpuType's array of one lane, which lacks QEX's
# operators (norm2 of expAH, for one).
template index*[T;V,L:static int](X: typedesc[GpuField[V,T]], I: typedesc[SiteV[L]]): typedesc =
  when V == L and not backendIsGpu:
    ptr T
  else:
    index(T, Simd[int])
template `[]`*[T;V,L:static int](x: GpuField[V,T], i: SiteV[L]): auto =
  when V == L and not backendIsGpu:
    x.p[][i[]]
  else:
    let s = i[] div V
    let v = i[] mod V
    x.p[][s][asSimd(v)]

proc `[]=`*[T;V,L:static int](r: GpuField[V,T], i: SiteV[L], x: auto) =
  when V == L and not backendIsGpu:  # a whole SIMD site
    r.p[][i[]] := x
  else:
    let s = i[] div V
    let v = i[] mod V
    r.p[][s][asSimd(v)] = x

template `{}`*(x: GpuField; i: int): untyped =
  ## lane i of x, lane i mod V of outer site i div V, as `{}` of a Field: a
  ## site of one lane with every backend, for code that works lane by lane
  ## (the RNG fills, one generator per lane).  With SIMD sites on the CPU a
  ## store to it loads and stores the whole vector: a kernel that writes
  ## lanes gives the lanes of an outer site to one thread.
  when typeof(x).V == 1 and backendIsCpu and has(typeof(x).T, Simd):
    x.p[][i][asSimd(0)]  # V = 1: x[SiteV[1](i)] is the SIMD site of one lane
  else:
    x[SiteV[1](i)]

# After the [] of GpuFields and GpuField: a kernel of a generic proc expands
# r.x[e] where the program instantiates it, and finds there only the []
# declared before these templates and those the program imports.  rd of a
# GpuSubField or a GpuFieldExpr (their [] follow below) or of a view of
# comms/halogpu needs the module of that [] in the program.
type
  GpuRead*[X] = object
    ## A view for reading, rd(x): its sites are values.  Lanes: a site is
    ## assigned whole to a value before it is used, so that a device loads it
    ## in one batch; whole SIMD sites: the site in place.  Kernels write
    ## through x itself.
    x*: X
template rd*(v: untyped): untyped = GpuRead[typeof(v)](x: v)
template `[]`*[X](r: GpuRead[X]; q: int): untyped =
  ## field or direction q of fields of one allocation, for reading
  rd(r.x[q])
template `[]`*[X; L:static int](r: GpuRead[X]; e: SiteV[L]): untyped =
  when X.V == L and not backendIsGpu: r.x[e]
  else:
    block:
      var gpuRdT {.noInit.}: evalType(r.x[e])
      gpuRdT := r.x[e]
      gpuRdT

# In a kernel each thread owns a fixed share of the sites of a field, and the
# loops over the field and over its subsets visit only those sites, so a
# kernel may run statements one after the other that read and write the
# same sites.  On a device the share is every nt-th lane from lane t; with
# the CPU backend, whole SIMD sites, a contiguous block of the even outer
# sites and one of the odd ones, visited in alternating chunks.

iterator ownedLanes(lo, hi, t, nt: int): int =
  ## lanes t + k nt in lo..<hi
  var i = t
  if i < lo: i += ((lo - i + nt - 1) div nt)*nt
  while i < hi:
    yield i
    i += nt

const ownChunk = 16  # outer sites of one parity in a row

iterator ownedOuter(n, ne, lo, hi, t, nt: int): int =
  ## outer sites in lo..<hi of the block of thread t of nt in the even sites
  ## 0..<ne and of its block in the odd sites ne..<n, in chunks of ownChunk
  ## that alternate between the two blocks.  Even site k and odd site k are
  ## neighbors: a loop that reads neighbors finds them in the cache when it
  ## comes to them as its own sites.
  let no = n - ne
  var i = max(lo, (ne*t) div nt)
  let i1 = min(hi, (ne*(t+1)) div nt)
  var j = max(lo, ne + (no*t) div nt)
  let j1 = min(hi, ne + (no*(t+1)) div nt)
  var odd = false
  while i < i1 or j < j1:
    let k0 = if odd: j else: i
    let k1 = min(k0 + ownChunk, if odd: j1 else: i1)  # below k0 for a block that is done
    if odd: j = k1 else: i = k1
    odd = not odd
    for k in k0 ..< k1: yield k  # one yield: the body of the loop expands once

when backendIsGpu:
  iterator items*[V:static int, T](x: GpuField[V,T]): SiteV[1] =
    ## in a kernel: the sites of x that this thread owns, one lane per index
    for i in ownedLanes(0, x.n*V, gpuThreadNum, gpuNumThreads): yield SiteV[1](i)
  iterator items*[V:static int, T](x: GpuSubField[V,T]): SiteV[1] =
    for i in ownedLanes(x.lo*V, x.hi*V, gpuThreadNum, gpuNumThreads): yield SiteV[1](i)
elif gpuSimd:
  iterator items*[V:static int, T](x: GpuField[V,T]): SiteV[V] =
    ## in a kernel: the sites of x that this thread owns, whole SIMD sites
    for i in ownedOuter(x.n, x.d.ne, 0, x.n, gpuThreadNum, gpuNumThreads): yield SiteV[V](i)
  iterator items*[V:static int, T](x: GpuSubField[V,T]): SiteV[V] =
    for i in ownedOuter(x.f.n, x.f.d.ne, x.lo, x.hi, gpuThreadNum, gpuNumThreads): yield SiteV[V](i)
else:  # lane by lane, through the views of lanes as on a device
  iterator items*[V:static int, T](x: GpuField[V,T]): SiteV[1] =
    for i in ownedOuter(x.n, x.d.ne, 0, x.n, gpuThreadNum, gpuNumThreads):
      for l in 0..<V: yield SiteV[1](V*i + l)
  iterator items*[V:static int, T](x: GpuSubField[V,T]): SiteV[1] =
    for i in ownedOuter(x.f.n, x.f.d.ne, x.lo, x.hi, gpuThreadNum, gpuNumThreads):
      for l in 0..<V: yield SiteV[1](V*i + l)

template gpuSites*(x: GpuField): untyped =
  items((let gpuF = x; gpuF))  # a copy: see gpuRange of backend/accel

template siteLanes*(V: static int): int =
  ## the lanes of the kernel indices SiteV of field loops: 1 on devices and
  ## with -d:gpuSimd=false, V with whole SIMD sites
  when backendIsGpu or not gpuSimd: 1 else: V

# In a generic proc Nim looks up the implicit items of `for e in f` where the
# proc is instantiated, so the generic code of a library writes items(f).
template even*[V:static int, T](x: GpuField[V,T]): GpuSubField[V,T] =
  GpuSubField[V,T](f: x, lo: 0, hi: x.d.ne)
template odd*[V:static int, T](x: GpuField[V,T]): GpuSubField[V,T] =
  GpuSubField[V,T](f: x, lo: x.d.ne, hi: x.n)
template all*[V:static int, T](x: GpuField[V,T]): GpuSubField[V,T] =
  GpuSubField[V,T](f: x, lo: 0, hi: x.n)
template `[]`*(x: GpuSubField, i: SiteV): untyped = x.f[i]

# Expressions of fields and numbers in a kernel: x[i] of an expression is the
# value at site index i, computed with the operators of the site types.

template atSite*(x: SomeNumber; i: SiteV): untyped = x
template atSite*(x: GpuField|GpuSubField|GpuFieldExpr; i: SiteV): untyped = x[i]

template `[]`*[OP:static string, A](e: GpuFieldExpr[OP,A]; i: SiteV): untyped =
  when OP == "+": atSite(e.args[0], i) + atSite(e.args[1], i)
  elif OP == "-": atSite(e.args[0], i) - atSite(e.args[1], i)
  elif OP == "*": atSite(e.args[0], i) * atSite(e.args[1], i)
  elif OP == "neg": -atSite(e.args[0], i)
  else: atSite(e.args[0], i).adj

# Nim binds a type class to one type per signature: the second operand of a
# binary operator has classes of its own names, so a matrix field times a
# vector field matches.
type
  GpuField2*[V:static int, T] = GpuFieldObj[V,T]
  GpuSubField2*[V:static int, T] = GpuSubField[V,T]
  GpuFieldExpr2*[OP:static string, A] = GpuFieldExpr[OP,A]
  SomeGpuField2* = GpuField2 | GpuSubField2 | GpuFieldExpr2

proc `+`*[X:SomeGpuField, Y:SomeGpuField2](x: X; y: Y): GpuFieldExpr["+",(X,Y)] = result.args = (x, y)
proc `+`*[X:SomeGpuField, Y:SomeNumber](x: X; y: Y): GpuFieldExpr["+",(X,Y)] = result.args = (x, y)
proc `+`*[X:SomeNumber, Y:SomeGpuField](x: X; y: Y): GpuFieldExpr["+",(X,Y)] = result.args = (x, y)
proc `-`*[X:SomeGpuField, Y:SomeGpuField2](x: X; y: Y): GpuFieldExpr["-",(X,Y)] = result.args = (x, y)
proc `-`*[X:SomeGpuField, Y:SomeNumber](x: X; y: Y): GpuFieldExpr["-",(X,Y)] = result.args = (x, y)
proc `-`*[X:SomeNumber, Y:SomeGpuField](x: X; y: Y): GpuFieldExpr["-",(X,Y)] = result.args = (x, y)
proc `*`*[X:SomeGpuField, Y:SomeGpuField2](x: X; y: Y): GpuFieldExpr["*",(X,Y)] = result.args = (x, y)
proc `*`*[X:SomeGpuField, Y:SomeNumber](x: X; y: Y): GpuFieldExpr["*",(X,Y)] = result.args = (x, y)
proc `*`*[X:SomeNumber, Y:SomeGpuField](x: X; y: Y): GpuFieldExpr["*",(X,Y)] = result.args = (x, y)
proc `-`*[X:SomeGpuField](x: X): GpuFieldExpr["neg",(X,)] = result.args = (x,)
proc adj*[X:SomeGpuField](x: X): GpuFieldExpr["adj",(X,)] = result.args = (x,)

template lanes(x: GpuField): int = x.n*x.V
template lanes(x: GpuSubField): int = (x.hi - x.lo)*x.f.V

proc viewRed[N: static int](n: int; ops: array[N, GpuRedOp]): GpuSum[array[N, float]] =
  ## the GpuSum of siteRed for N values, one for each N, with room for the
  ## largest launch so far
  var s {.global.}: GpuSum[array[N, float]]
  var sn {.global.} = 0  # the threads s has room for
  if s.isNil or sn < n:  # also n = 0, a rank without sites
    if not s.isNil: s.free
    s = newGpuSum[array[N, float]](n)
    sn = n
  s.mx = redMask(ops)
  s

template siteRed*[N: static int](x: GpuField|GpuSubField; e: untyped; ops: array[N, GpuRedOp];
                                body: untyped): array[N, float] =
  ## Outside kernels and threads blocks: body gives an array[N, float] of
  ## the values of site e (sums or maxima over its lanes), and the result
  ## combines them over the sites of x and the ranks, component c with
  ## ops[c].  Sums in an order fixed by the thread count (GpuSum), one lane
  ## per device thread.  A maximum needs sites of x on every rank: a rank
  ## without them stops the program.  Body may also write site e of fields,
  ## as the statements of a kernel do.  The kernel is queued and the read of
  ## the sums waits for it, so body names views and plain data, no Field.
  block:
    let gpuX = x
    let gpuL = lanes(gpuX)
    let gpuS = viewRed[N](gpuL, ops)
    let gpuM = gpuS.mx
    onGpuQueue(gpuL):
      var a: array[N, float]
      var has = false
      for e in items(gpuX):
        let v: array[N, float] = body
        for c in 0..<N:
          if ((gpuM shr c) and 1) == 0: a[c] += v[c]
          elif not has or v[c] > a[c]: a[c] = v[c]
        has = true
      gpuS.reduce(a, has)
    var r = gpuS.value
    let gpuC = getDefaultComm()
    if gpuM == 0: gpuC.allReduce(addr r[0], N)
    else:
      for c in 0..<N:
        if ((gpuM shr c) and 1) == 0: gpuC.allReduce(r[c])
        else: gpuC.allReduceMax(r[c])
    r

proc norm2*(x: GpuField|GpuSubField): float =
  ## outside kernels and threads blocks: |x|^2 over the sites and the ranks
  let s = siteRed(x, e, [roSum]):
    var t: evalType(norm2(x[e]))
    inorm2(t, x[e])  # one multiply-add per real
    [float(simdSum(t))]
  s[0]

proc redot*(x: GpuField|GpuSubField; y: GpuField2|GpuSubField2): float =
  ## outside kernels and threads blocks: Re (x, y) over the sites of x and
  ## the ranks
  siteRed(x, e, [roSum], [float(simdSum(redot(x[e], y[e])))])[0]

template assignOp(op: untyped) =
  template op*(r: GpuField|GpuSubField; x: SomeGpuField|SomeNumber) =
    ## in a kernel: the statement at the sites of r that this thread owns
    block:
      let gpuR = r  # a copy: see gpuRange of backend/accel
      let gpuX = x
      for gpuE in items(gpuR):
        op(gpuR[gpuE], atSite(gpuX, gpuE))
assignOp(`:=`)
assignOp(`+=`)
assignOp(`-=`)
assignOp(`*=`)


proc toGpu*(g: var GpuField, c: Field) =
  g.d.n = c.l.nSitesOuter
  g.d.ne = c.l.nEvenOuter
  when not beSharedMem:
    tic("toGpuField")
    pushGpuMemTag("Field"&capitalizeAscii(displayName(typeof(g.T))))
    let pgm = getGpuMem(addr c[0], g.bytes)
    popGpuMemTag()
    g.d.p = cast[type g.p](pgm.p)
    g.pgm = pgm
    toc("getGpuMem")
    pgm.copyIn(addr c[0])
    toc("copyIn",flops=pgm.bytes)
  else:
    g.d.p = cast[type g.p](addr c[0])

proc gpuFieldView*[V:static int](lo: Layout[V]; T: typedesc; p: pointer): auto =
  ## a field view of device memory p that holds a field of lo with element
  ## type T, as gpuMalloc gives it
  var g: GpuField[V, gpuType(T)]
  g.d.n = lo.nSitesOuter
  g.d.ne = lo.nEvenOuter
  g.d.p = cast[typeof(g.d.p)](p)
  g

proc toGpu*(c: Field): auto =
  var g: gpuType(typeof c)
  g.toGpu(c)
  g

template getGpu*(x: Field, g: GpuField): auto = g

proc fromGpu*(x: Field) =
  when not beSharedMem:
    tic("fromGpuField")
    let pgm = getGpuMem(addr x[0])
    pgm.copyOut(addr x[0])
    toc("copyOut",flops=pgm.bytes)

template fromGpu*(x: Field, g: GpuField) = fromGpu(x)

proc toGpu*(g: GpuSeq[GpuField], c: seq[Field], pgm: ptr GpuMem) =
  if pgm.needsCopyIn:
    tic("toGpuSeqFieldNew")
    var t = newSeq[typeof(g[0])](g.n)
    for i in 0..<g.n:
      t[i].toGpu(c[i])
    toc("toGpu")
    pgm.copyIn(addr t[0])
    toc("copyIn")
  else:
    tic("toGpuSeqFieldOld")
    for i in 0..<g.n:
      discard toGpu(c[i])
    toc("toGpu")

proc fromGpu*(c: var seq[Field], g: GpuSeq[GpuField], pgm: ptr GpuMem) =
  if pgm.needsCopyOut:
    tic("fromGpuSeqFieldNew")
    var t = newSeq[typeof(g[0])](g.n)
    pgm.copyOut(addr t[0])
    toc("copyOut")
    for i in 0..<g.n:
      c[i].fromGpu(t[i])
    toc("fromGpu")
  else:
    tic("fromGpuSeqFieldOld")
    for i in 0..<g.n:
      fromGpu(c[i])
    toc("fromGpu")

#[
proc copyFromGpu*(x: seq[Field], g: GpuSeq[GpuField]) =
  tic("copyFromGpuSeqField")
  #for i in 0..<x.len:
  #  var t {.noInit.}: typeof g[i]
  #  gpuMemCpyToCpu(addr t, addr g[i], sizeof(t))
  #  x[i].fromGpu(t)
  var t = newSeq[GpuField](g.n)
  gpuMemCpyToCpu(addr t[0], addr g[0], g.bytes)
  for i in 0..<x.len:
    x[i].fromGpu(t[i])
  toc("end")
]#






type
  CgFieldObj*[T] = CpuGpu[T, gpuType(T)]
  CgField*[T] = ref CpuGpu[T, gpuType(T)]
  CgFld*[C:Field,G:GpuField] = ref CpuGpu[C, G]
  CgFld2*[C:Field,G:GpuField] = ref CpuGpu[C, G]
template `[]`*(x: CgFld, i: int): auto = x.cpu[i]
template numberType*[T:CgFld](x: typedesc T): typedesc = numberType(T.C)
#template numberType*[T:CgFld](x: T): typedesc = numberType(T.C)
template `:=`*(r: CgFld, x: SomeNumber) =
  r.cpu := x
template gpuSites*(x: CgFld): untyped = items(x.gpu)

template displayName*[T](t: typedesc[Color[T]]): string =
  "Color" & displayName(T)
template displayName*[N:static int,T](t: typedesc[VectorArray[N,T]]): string =
  "Vector" & $N
template displayName*[N,M:static int,T](t: typedesc[MatrixArray[N,M,T]]): string =
  "Matrix" & $N & "," & $M
template displayName*[V:static int,T](t: typedesc[GpuField[V,T]]): string =
  "Field" & displayName(T)

proc newCgField*(c: Field): auto =
  ## The device copy of c goes with c's storage, which other CgFields and
  ## kernels may share.
  type C = typeof c
  type CG = CgFieldObj[C]
  var r: ref CG
  r.new
  r.cpu = c
  r.gpu.d.n = c.l.nSitesOuter
  r.gpu.d.ne = c.l.nEvenOuter
  when not beSharedMem:
    #r.gpu.p = cast[type r.gpu.p](gpuMalloc(r.gpu.bytes))
    pushGpuMemTag("Field"&capitalizeAscii(displayName(typeof(r.gpu.T))))
    let pgm = getGpuMem(addr c[0], r.gpu.bytes)
    popGpuMemTag()
    r.gpu.d.p = cast[type r.gpu.p](pgm.p)
    r.gpu.pgm = pgm
    #echo "malloc: ", cast[int](r.gpu.p)
  else:
    r.gpu.d.p = cast[type r.gpu.p](addr r.cpu[0])
  r
proc CgColorVector*(lo: Layout): auto = newCgField(lo.ColorVector())
proc CgColorMatrix*(lo: Layout): auto = newCgField(lo.ColorMatrix())
proc CgColorVectorS*(lo: Layout): auto = newCgField(lo.ColorVectorS())
proc CgColorMatrixS*(lo: Layout): auto = newCgField(lo.ColorMatrixS())
proc CgColorVectorD*(lo: Layout): auto = newCgField(lo.ColorVectorD())
proc CgColorMatrixD*(lo: Layout): auto = newCgField(lo.ColorMatrixD())

template toGpu*(g: GpuField, x: CgFld, cpy: bool) =
  when not beSharedMem:
    g.pgm.touch
    if cpy:
      tic("toGpuCgField")
      gpuMemCpyToGPU(g.p, addr x.cpu[0], g.bytes)
      g.pgm.wasCopiedIn
      toc("gpuMemCpyToGPU")

template getGpu*(x: CgFld, g: GpuField): auto = g

template fromGpu*(x: CgFld, g: GpuField, cpy: bool) =
  when not beSharedMem:
    if cpy:
      tic("fromGpuCgField")
      gpuMemCpyToCPU(addr x.cpu[0], g.p, g.bytes)
      g.pgm.wasCopiedOut
      toc("gpuMemCpyToCPU")

template `*`*(x: SomeNumber, y: CgFld): auto = x * y.cpu
template `*`*(x: CgFld, y: CgFld2): auto = x.cpu * y.cpu
template `+`*(x: SomeField, y: CgFld): auto = x + y.cpu
template `:=`*(x: var CgFld, y: SomeField) =
  x.cpu := y
template `:=`*(x: var CgFld, y: CgFld) =
  x.cpu := y.cpu
