import qex
import physics/qcdTypes
import backend/[accel,cpugpu,cgfield]
import bench/commonBench
import parseUtils
import std/[nativesockets, hashes, sets]
import sequtils, strutils
import comms/[halo,gather,qmp,commsQmp]
const Backend {.strdefine.} = "CPU"
const ipc = Backend in ["CUDA", "HIP", "OpenMP", "SYCL"]  # peers on a host map device memory
when Backend == "CUDA": import comms/cudaipc
elif Backend == "HIP": import comms/hipipc
elif ipc: import comms/zeipc

type
  GpuHaloLayout*[V:static int] = object
    #lo*: L  # layout
    #outerExt*: seq[int32]  # extended outer lattice size
    #offset*: seq[int32]  # offset of outer lattice in extended outer
    #lex*: seq[int32]  # outerExt lex index of extended sites
    #index*: seq[int32]  # index of extended site for given lex index
    #neighborFwd*: gpuSeq[gpuSeq[int32]]  # fwd neighbor for extended outer lattice
    #neighborBck*: gpuSeq[gpuSeq[int32]]  # bck neighbor for extended outer lattice
    neighborFwd*: GpuSeq[ptr UncheckedArray[int32]]  # fwd neighbor for extended outer lattice
    neighborBck*: GpuSeq[ptr UncheckedArray[int32]]  # bck neighbor for extended outer lattice
    nOut*: int  # sites in outer lattice
    nExt*: int  # sites in extended outer lattice
    #nOutPar*: array[2,int]  # sites in outer lattice by parity
    #nExtPar*: array[2,int]  # sites in extended outer lattice by parity

proc nbrFwd*[T](ghl: GpuHaloLayout, mu: int, s: T): T =
  let i = (s.V*s[]) div ghl.V
  let j = (s.V*s[]) mod ghl.V
  let n0 = ghl.neighborFwd[mu][i]
  let s0 = T((n0*ghl.V+j)div(s.V))
  result = s0

proc nbrBck*[T](ghl: GpuHaloLayout, mu: int, s: T): T =
  let i = (s.V*s[]) div ghl.V
  let j = (s.V*s[]) mod ghl.V
  let n0 = ghl.neighborBck[mu][i]
  let s0 = T((n0*ghl.V+j)div(s.V))
  result = s0

proc setRO(x: seq[seq]) =
  gpuMemFlagsExcl(addr x[0], {gmCpuWrite,gmGpuWrite}) # set read only
  for i in 0..<x.len:
    gpuMemFlagsExcl(addr x[i][0], {gmCpuWrite,gmGpuWrite}) # set read only

var pinned: HashSet[pointer]  # halo layouts with read only device tables

proc toGpu*(g: var GpuHaloLayout, c: HaloLayout) =  # TODO implement copyIn once
  ## The tables are read only on the device, and their entries, keyed by the
  ## addresses of c's seqs, keep c alive until freeGpuMem(c): new seqs at
  ## those addresses would get the old tables.  On the main thread, as all
  ## uses of the GPU memory table.
  tic("toGpuHaloLayout")
  g.nOut = c.nOut
  g.nExt = c.nExt
  pushGpuMemTag("nbrFwd")
  g.neighborFwd.toGpu(c.neighborFwd)
  setRO(c.neighborFwd)
  popGpuMemTag()
  toc("nbrFwd")
  pushGpuMemTag("nbrBck")
  g.neighborBck.toGpu(c.neighborBck)
  setRO(c.neighborBck)
  popGpuMemTag()
  if not pinned.containsOrIncl(cast[pointer](c)): GC_ref(c)
  toc("nbrBck")

proc toGpu*(c: HaloLayout): auto =
  var g: GpuHaloLayout[c.lo.V]
  g.toGpu(c)
  g

template getGpu*(c: HaloLayout, g: GpuHaloLayout): auto = g

proc fromGpu*(c: HaloLayout, g: GpuHaloLayout) =
  tic("fromGpuHaloLayout")
  c.neighborFwd.fromGpu(g.neighborFwd)
  toc("nbrFwd")
  c.neighborBck.fromGpu(g.neighborBck)
  toc("nbrBck")

proc freeGpuMem*(c: HaloLayout) =
  ## Frees the device tables of c and lets c go: on the main thread, not in
  ## a finalizer.
  freeGpuMem addr c.neighborFwd[0]
  for i in 0..<c.neighborFwd.len:
    freeGpuMem addr c.neighborFwd[i][0]
  freeGpuMem addr c.neighborBck[0]
  for i in 0..<c.neighborBck.len:
    freeGpuMem addr c.neighborBck[i][0]
  if not pinned.missingOrExcl(cast[pointer](c)): GC_unref(c)

type
  GpuHalo*[V:static int,F,T] = object
    layout*: GpuHaloLayout[V]
    field*: F
    halo*: GpuSeq[T]
    nOut*: int  # sites in outer lattice
    nExt*: int  # sites in extended outer lattice
    #nOutPar*: array[2,int]  # sites in outer lattice by parity
    #nExtPar*: array[2,int]  # sites in extended outer lattice by parity
proc displayName*(x: typedesc[GpuHalo]): string =
  result = "GpuHalo"

proc indexPtr*[V:static int,F,T](h: GpuHalo[V,F,T], i: SomeInteger): ptr T =
  #doAssert(i>=0)
  #if i>=h.nExt: echo "i: ", i, "  nExt: ", h.nExt
  #doAssert(i<h.nExt)
  let k = i - h.nOut
  result = if k<0: addr h.field.p[i] else: addr h.halo[k]
template `[]`*(h: GpuHalo, i: SomeInteger): auto = indexPtr(h,i)[]
template `[]`*[F,T;VV,L:static int](h: GpuHalo[VV,F,T], i: SiteV[L]): auto =
  when F.V == L:
    h[i[]]
  else:
    let s = i[] div F.V
    let v = i[] mod F.V
    h[s][asSimd(v)]

proc `[]=`*(h: GpuHalo, i: SomeInteger, x: auto) =
  let k = i - h.nOut
  if k < 0:
    h.field[i] = x
  else:
    h.halo[k] := x

template gpuType*[L,F,T](c: typedesc[Halo[L,F,T]]): typedesc =
  GpuHalo[L.V, gpuType F, gpuType T]

proc gpuFlagsExcl*(x: Halo, f: set[gmFlags]) =
  gpuMemFlagsExcl(addr x.halo[0], f)
proc gpuFlagsIncl*(x: Halo, f: set[gmFlags]) =
  gpuMemFlagsIncl(addr x.halo[0], f)

proc toGpu*(g: var GpuHalo, c: Halo) =
  tic("toGpuHalo")
  g.nOut = c.nOut
  g.nExt = c.nExt
  pushGpuMemTag("Halo")
  g.layout.toGpu(c.layout)
  toc("Layout")
  g.field.toGpu(c.field)
  toc("Field")
  g.halo.toGpu(c.halo)
  popGpuMemTag()
  toc("Halo")

proc toGpu*[L,F,T](c: Halo[L,F,T]): auto {.noInit.} =
  var g {.noInit.}: GpuHalo[L.V, gpuType F, gpuType T]
  g.toGpu(c)
  g

template getGpu*(c: Halo, g: GpuHalo): auto = g

proc fromGpu*(c: var Halo, g: GpuHalo) =
  tic("fromGpuHalo")
  c.field.fromGpu(g.field)
  toc("Field")
  c.halo.fromGpu(g.halo)
  toc("Halo")

proc fromGpu*(c: var Halo) =
  tic("fromGpuHalo")
  c.field.fromGpu()
  toc("Field")
  c.halo.fromGpu()
  toc("Halo")

proc toGpu*(g: var GpuSeq[GpuHalo], c: seq[Halo], pgm: ptr GpuMem) =
  ## The device seq is copied in at each kernel: a new seq of halos may take
  ## the address of a freed one.
  tic("toGpuSeqHalo")
  var t = newSeq[typeof g[0]](g.n)
  for i in 0..<g.n:
    t[i].toGpu(c[i])
  toc("loopToGpu")
  pgm.copyIn(addr t[0])
  toc("copyIn")

proc fromGpu*(c: var seq[Halo], g: GpuSeq[GpuHalo], pgm: ptr GpuMem) =
  ## Kernels change the data of the halos, not the device seq.
  tic("fromGpuSeqHalo")
  for i in 0..<g.n:
    c[i].fromGpu()
  toc("loopFromGpu")

proc toDevice*[T](x: seq[T]): ptr UncheckedArray[T] =
  ## Device copy of x, nil if x is empty.
  if x.len > 0:
    result = cast[ptr UncheckedArray[T]](gpuMalloc(x.len*sizeof(T)))
    gpuMemCpyToGpu(result, unsafeAddr x[0], x.len*sizeof(T))

proc haloSites*(gm: GatherMap; v: int): seq[int32] =
  ## For newGpuHaloEx with sites: the position in the halo of each halo lane
  ## that gm fills, in the numbering of gm, or -1.  The halo keeps the halo
  ## sites (v lanes) with a received lane, whole, in their order; a halo site
  ## whose lanes all copy sites of this rank is left to the kernels, which
  ## read those sites.
  var top = -1
  for d in gm.rdest: top = max(top, int d)
  for d in gm.ldest: top = max(top, int d)
  let ns = (top + v) div v
  var keep = newSeq[bool](ns)
  for d in gm.rdest: keep[int(d) div v] = true
  result = newSeq[int32](ns*v)
  var k = 0
  for g in 0..<ns:
    for l in 0..<v:
      result[g*v + l] = if keep[g]: int32(k*v + l) else: -1
    if keep[g]: inc k

proc blockStarts*(ms: seq[MsgInfo]; v: int): seq[int32] =
  ## With blocks: the first position of each message and, last, their count:
  ## every message starts a block of v positions.
  var b = 0
  for m in ms:
    result.add int32 b
    b += (int(m.count) + v - 1) div v * v
  result.add int32 b

proc recvPos*(gm: GatherMap; v: int): seq[int32] =
  ## With blocks: the receive position of each received element of gm.
  result = newSeq[int32](gm.rdest.len)
  let bs = blockStarts(gm.rmsginfo, v)
  for i, m in gm.rmsginfo:
    for k in 0..<int(m.count): result[int(m.start) + k] = bs[i] + int32(k)

proc haloSource*[L](hl: HaloLayout[L], gm: GatherMap; sites = false; blocks = false): seq[int32] =
  ## For each halo lane V*(i-nOut)+l filled by gm: the local site copied into
  ## it, or V*nOut + its position in the receive buffer; -1 for lanes gm
  ## leaves out.  sites and blocks as given to newGpuHaloEx.
  result = newSeq[int32](L.V*(hl.nExt - hl.nOut))
  for i in 0..<result.len: result[i] = -1
  for k in 0..<gm.ldest.len: result[gm.ldest[k]] = gm.lidx[k]
  if sites and backendIsCpu:
    let hp = haloSites(gm, L.V)
    for d in gm.rdest: result[d] = int32(L.V*hl.nOut + hp[d])
  elif blocks:
    let rp = recvPos(gm, L.V)
    for k in 0..<gm.rdest.len: result[gm.rdest[k]] = int32(L.V*hl.nOut) + rp[k]
  else:
    for k in 0..<gm.rdest.len: result[gm.rdest[k]] = int32(L.V*hl.nOut + k)

var haloIpc* = true  ## peers on the same host store into each other's device memory, with the GPU backends

type
  GpuHaloEx*[T] = ref object
    ## Halo exchange of a field in device memory in the qex SIMD layout: real
    ## c of site i at ((i div v)*ne + c)*v + i mod v for v lanes.  The
    ## buffers hold message m at ne*m.start, with
    ## component c of its k-th site at ne*m.start + c*m.count + k; with
    ## blocks, in the layout of a field, see newGpuHaloEx.  Send
    ## slot k takes component c at sdst[k][c*sstr[k]]: in sbuf, or, for peers
    ## on the same host with a GPU backend, directly in their rbuf through a
    ## Level Zero, CUDA or HIP IPC mapping, announced with a one byte
    ## message.  The CPU backend sends sbuf to every peer.  A kernel producing the
    ## field stores site i in its slots sslot[s*n + i], s < nslot, with
    ## sendSite; pack does it for a whole field.  After wait, receive position
    ## p has component c at rbuf[rofs[p] + c*rstr[p]], see recvSite.  Local
    ## halo sites are left to the caller, see haloSource.
    ## A peer rewrites rbuf in its next exchange; callers order exchanges of
    ## the same object with a global sum or barrier in between.
    ##
    ## With sites, on the CPU backend, rbuf holds halo sites in the layout
    ## of a field, for kernels that compute on SIMD vectors: the halo sites
    ## with a received lane (haloSites), nrecv their lanes.  Their lanes that
    ## copy sites of this rank are send slots as well, so sendSite and pack
    ## fill them, and wait copies the received lanes in from the buffer of
    ## the messages.
    ne*, n*, v*: int  # reals per site, local sites, lanes
    nsend*, nrecv*, nslot*: int  # send slots, receive positions, slots per site at most
    sites*: bool
    mbuf: ptr UncheckedArray[T]  # with sites: the receive buffer of the messages
    mdst, mofs, mstr: ptr UncheckedArray[int32]  # with sites, per received element: its halo lane, its component 0 and stride in mbuf
    nmsg: int  # with sites: the received elements
    busy: bool  # with sites: messages started and not copied in
    sidx*: ptr UncheckedArray[int32]  # local site of each send slot
    sslot*: ptr UncheckedArray[int32]  # [nslot][n]: send slots of each site, -1 for none
    sdst*: ptr UncheckedArray[ptr UncheckedArray[T]]  # component 0 of each send slot
    sstr*: ptr UncheckedArray[int32]  # component stride of each send slot
    rofs*, rstr*: ptr UncheckedArray[int32]  # component 0 and stride of each receive position
    sbuf*, rbuf*: ptr UncheckedArray[T]
    smsg*, rmsg*: seq[MsgInfo]
    speer*, rpeer*: seq[bool]  # messages stored directly in the peer rbuf
    peers: seq[pointer]  # opened IPC mappings
    comm: Comm
    flags: seq[char]
    mems: seq[QMP_msgmem_t]
    msg: QMP_msghandle_t  # all receives and sends, declared once

proc newGpuHaloEx*[T](gm: GatherMap, ne, n, v: int, c: Comm; sites = false; blocks = false): GpuHaloEx[T] =
  ## sites: the halo as sites where kernels compute on SIMD vectors (the CPU
  ## backend).  Use haloSource with the same sites.
  ## blocks: the buffers in the layout of a field, position p with component
  ## c at (p div v)*ne*v + c*v + p mod v, each message from a block of v
  ## positions on (blockStarts, recvPos): kernels read the receive buffer as
  ## the sites after those of a field.  The positions between the messages
  ## hold zeros.
  tic("newGpuHaloEx")
  let st = sites and backendIsCpu
  doAssert not (st and blocks)
  var ex = GpuHaloEx[T](ne: ne, n: n, v: v, nsend: gm.sidx.len, nrecv: gm.rdest.len, comm: c, sites: st)
  let sb = blockStarts(gm.smsginfo, v)
  let rb = blockStarts(gm.rmsginfo, v)
  if blocks: ex.nrecv = int rb[^1]
  template soff(i: int): int = (if blocks: ne*int(sb[i]) else: ne*int(gm.smsginfo[i].start))  # message i in sbuf
  template roff(i: int): int = (if blocks: ne*int(rb[i]) else: ne*int(gm.rmsginfo[i].start))  # message i in rbuf
  template mlen(m: MsgInfo): int = (if blocks: ne*((int(m.count) + v - 1) div v * v) else: ne*int(m.count))
  var sidx = gm.sidx
  var hp: seq[int32]  # with sites: the halo position of each halo lane
  var ld: seq[int32]  # with sites: the halo positions filled from this rank
  if st:
    hp = haloSites(gm, v)
    ex.nrecv = 0
    for q in hp: ex.nrecv = max(ex.nrecv, int(q) + 1)
    ex.nmsg = gm.rdest.len
    for i, d in gm.ldest:
      if hp[d] >= 0:  # slots after those of the messages
        sidx.add gm.lidx[i]
        ld.add hp[d]
    ex.nsend = sidx.len
  ex.sidx = sidx.toDevice
  if gm.sidx.len > 0:
    ex.sbuf = cast[ptr UncheckedArray[T]](gpuMalloc(ne*(if blocks: int sb[^1] else: gm.sidx.len)*sizeof(T)))
  if ex.nrecv > 0:
    ex.rbuf = cast[ptr UncheckedArray[T]](gpuMalloc(ne*ex.nrecv*sizeof(T)))
  if st and ex.nmsg > 0:
    ex.mbuf = cast[ptr UncheckedArray[T]](gpuMalloc(ne*ex.nmsg*sizeof(T)))
  if blocks:  # messages carry their blocks whole; peers store only their positions
    for k in 0..1:
      let b = if k == 0: ex.sbuf else: ex.rbuf
      let m = if k == 0: ne*int(sb[^1]) else: ne*ex.nrecv
      if m > 0:
        onGpu(m):
          for i in gpuRange(m): b[i] = T(0)
  ex.smsg = gm.smsginfo
  ex.rmsg = gm.rmsginfo
  ex.flags.newSeq(1 + ex.rmsg.len)
  var cnt = newSeq[int32](n)
  for j in sidx: inc cnt[j]
  for j in 0..<n: ex.nslot = max(ex.nslot, int cnt[j])
  var sl = newSeq[int32](ex.nslot*n)
  for k in 0..<sl.len: sl[k] = -1
  for j in 0..<n: cnt[j] = 0
  for k, j in sidx:
    sl[cnt[j]*n + j] = int32 k
    inc cnt[j]
  ex.sslot = sl.toDevice
  var ro = newSeq[int32](ex.nrecv)
  var rs = newSeq[int32](ex.nrecv)
  if st:
    for p in 0..<ex.nrecv:
      ro[p] = int32((p div v)*ne*v + p mod v)
      rs[p] = int32 v
    var mo = newSeq[int32](ex.nmsg)
    var ms = newSeq[int32](ex.nmsg)
    for m in ex.rmsg:
      for k in 0..<m.count:
        mo[m.start+k] = int32(ne*m.start + k)
        ms[m.start+k] = int32 m.count
    var md = newSeq[int32](ex.nmsg)
    for k, d in gm.rdest: md[k] = hp[d]
    ex.mdst = md.toDevice
    ex.mofs = mo.toDevice
    ex.mstr = ms.toDevice
  elif blocks:
    for p in 0..<ex.nrecv:
      ro[p] = int32((p div v)*ne*v + p mod v)
      rs[p] = int32 v
  else:
    for m in ex.rmsg:
      for k in 0..<m.count:
        ro[m.start+k] = int32(ne*m.start + k)
        rs[m.start+k] = int32 m.count
  ex.rofs = ro.toDevice
  ex.rstr = rs.toDevice
  ex.speer.newSeq(ex.smsg.len)
  ex.rpeer.newSeq(ex.rmsg.len)
  when ipc:
    var host = newSeq[float](c.size)  # host name hash of each rank
    # 52 bits, exact in float64: a collision would map a remote rank as a peer
    host[c.rank] = float(hash(getHostname()) and ((1 shl 52) - 1))
    c.allReduce(addr host[0], c.size)
    for i, m in ex.smsg: ex.speer[i] = haloIpc and host[m.rank] == host[c.rank]
    for i, m in ex.rmsg: ex.rpeer[i] = haloIpc and host[m.rank] == host[c.rank]
    toc("hosts")
    var rout = newSeq[GpuIpc](ex.rmsg.len)
    var sin = newSeq[GpuIpc](ex.smsg.len)
    # The transfers use rout and sin until the waits, and the comm calls
    # allocate: under refc keep both referenced (see makeGatherMap in gather).
    when not defined(gcDestructors):
      GC_ref(rout)
      GC_ref(sin)
    var ns, nr = 0
    for i, m in ex.rmsg:
      if ex.rpeer[i]:
        rout[i] = ipcExport(addr ex.rbuf[roff(i)])
        c.pushSend(m.rank, addr rout[i], sizeof(GpuIpc))
        inc ns
    for i, m in ex.smsg:
      if ex.speer[i]:
        c.pushRecv(m.rank, addr sin[i], sizeof(GpuIpc))
        inc nr
    if nr > 0: c.waitRecvs(nr)
    if ns > 0: c.waitSends(ns)
    when not defined(gcDestructors):
      GC_unref(rout)
      GC_unref(sin)
    toc("handles")
  var sd = newSeq[ptr UncheckedArray[T]](ex.nsend)
  var ss = newSeq[int32](ex.nsend)
  for i, p in ld:
    sd[gm.sidx.len + i] = cast[ptr UncheckedArray[T]](addr ex.rbuf[ro[p]])
    ss[gm.sidx.len + i] = int32 v
  for i, m in ex.smsg:
    var base = cast[ptr UncheckedArray[T]](addr ex.sbuf[soff(i)])
    when ipc:
      if ex.speer[i]:
        let (b, p) = ipcOpen(sin[i])
        ex.peers.add b
        base = cast[ptr UncheckedArray[T]](p)
    for k in 0..<m.count:
      if blocks:
        sd[m.start+k] = cast[ptr UncheckedArray[T]](addr base[(k div v)*ne*v + k mod v])
        ss[m.start+k] = int32 v
      else:
        sd[m.start+k] = cast[ptr UncheckedArray[T]](addr base[k])
        ss[m.start+k] = int32 m.count
  when ipc:
    c.barrier  # every peer has opened the handles we exported
    for i in 0..<ex.rmsg.len:
      if ex.rpeer[i]: ipcPut(rout[i])
  ex.sdst = sd.toDevice
  ex.sstr = ss.toDevice
  toc("peers")
  let qc = CommQmp(c).comm
  var hs: seq[QMP_msghandle_t]
  for i, m in ex.rmsg:
    let rbf = if st: ex.mbuf else: ex.rbuf
    let mm = if ex.rpeer[i]: QMP_declare_msgmem(addr ex.flags[1+i], 1)
             else: QMP_declare_msgmem(addr rbf[roff(i)], csize_t(mlen(m)*sizeof(T)))
    ex.mems.add mm
    hs.add QMP_comm_declare_receive_from(qc, mm, cint m.rank, 0)
  for i, m in ex.smsg:
    let mm = if ex.speer[i]: QMP_declare_msgmem(addr ex.flags[0], 1)
             else: QMP_declare_msgmem(addr ex.sbuf[soff(i)], csize_t(mlen(m)*sizeof(T)))
    ex.mems.add mm
    hs.add QMP_comm_declare_send_to(qc, mm, cint m.rank, 0)
  if hs.len > 0: ex.msg = QMP_declare_multiple(addr hs[0], cint hs.len)
  ex

template sendSite*(sl, sd, st: untyped; nslot, n, i, c0: int; v: untyped) =
  ## Stores v as reals c0, c0+1, ... of site i in its send slots, inside a
  ## kernel.
  for s in 0..<nslot:
    let k = int sl[s*n + i]
    if k >= 0:
      let dp = sd[k]
      let sk = int st[k]
      for c in 0..<v.len: dp[(c0+c)*sk] = v[c]

template recvSite*(ro, rs, rb: untyped; p: int; v: untyped) =
  ## Loads receive position p into v, inside a kernel.
  let o = int ro[p]
  let sk = int rs[p]
  for c in 0..<v.len: v[c] = rb[o + c*sk]

template packAt*(si, sd, st: untyped; ne, ns, v, t: int; f: untyped) =
  ## Stores real t of the send slots of f, component t div ns of slot
  ## t mod ns, inside a kernel.
  let c = t div ns
  let k = t - c*ns
  let j = int si[k]
  sd[k][c*int st[k]] = f[((j div v)*ne + c)*v + j mod v]

proc pack*[T](ex: GpuHaloEx[T], f: ptr UncheckedArray[T]) =
  ## Stores the send slots of f; returns before the kernel completes, start
  ## waits for it.
  let ne = ex.ne
  let v = ex.v
  let ns = ex.nsend
  let si = ex.sidx
  let sd = ex.sdst
  let st = ex.sstr
  onGpuQueue(ne*ns):
    for t in gpuRange(ne*ns): packAt(si, sd, st, ne, ns, v, t, f)

proc start*[T](ex: GpuHaloEx[T]) =
  ## Starts the receives and sends after the queued kernels storing the
  ## slots complete; MPI reads the device buffers directly.  Without
  ## messages nothing waits, so that the kernels of a rank without
  ## neighbors queue up.
  if ex.mems.len > 0:
    gpuWaitAsync()
    discard QMP_start(ex.msg)
    ex.busy = true

proc wait*[T](ex: GpuHaloEx[T]; sync = true) =
  ## Waits for the messages; with sync and no messages, for the queued
  ## kernels instead, so that the host may read what they wrote.
  ## With sites, copies the received lanes into the halo, once per start.
  if ex.mems.len > 0:
    discard QMP_wait(ex.msg)
    if ex.sites and ex.busy:
      ex.busy = false
      let ne = ex.ne
      let v = ex.v
      let nm = ex.nmsg
      let rb = ex.rbuf
      let mb = ex.mbuf
      let ro = ex.rofs
      let md = ex.mdst
      let mo = ex.mofs
      let ms = ex.mstr
      onGpu(ne*nm):
        for t in gpuRange(ne*nm):
          let c = t div nm
          let k = t - c*nm
          rb[int(ro[md[k]]) + c*v] = mb[int(mo[k]) + c*int(ms[k])]
  elif sync: gpuWaitAsync()

proc free*[T](ex: GpuHaloEx[T]) =
  if ex.mems.len > 0:
    QMP_free_msghandle(ex.msg)
    for m in ex.mems: QMP_free_msgmem(m)
    ex.mems.setLen(0)
  when ipc:
    for p in ex.peers: ipcClose(p)
    ex.peers.setLen(0)
    ex.comm.barrier  # peers unmap our rbuf before it is freed
  for p in [pointer ex.sidx, ex.sslot, ex.sdst, ex.sstr, ex.rofs, ex.rstr, ex.sbuf, ex.rbuf,
            ex.mbuf, ex.mdst, ex.mofs, ex.mstr]:
    if p != nil: gpuFree(p)
  ex.mbuf = nil
  ex.mdst = nil
  ex.mofs = nil
  ex.mstr = nil
  ex.sidx = nil
  ex.sslot = nil
  ex.sdst = nil
  ex.sstr = nil
  ex.rofs = nil
  ex.rstr = nil
  ex.sbuf = nil
  ex.rbuf = nil

proc testPlaq(g:auto) =
  tic "testPlaq"
  let lo = g[0].l
  let nd = lo.nDim
  let hl = lo.makeHaloLayout([1,1,1,1],[0,0,0,0])
  toc "makeHaloLayout"
  type HM = HaloMap[type lo]
  let comm = getDefaultComm()
  var hm = newSeq[HM](nd)
  for mu in 0..<nd:
    var offsets = newSeq[seq[int32]](0)
    for nu in 0..<nd:
      if nu == mu: continue
      var t = newSeq[int32](nd)
      t[nu] = 1
      offsets.add t
    hm[mu] = hl.makeHaloMap(comm, offsets)
  toc "makeHaloMap"
  type H = type makeHalo(hl, g[0])
  var h = newSeq[H](nd)
  for d in 0..<nd:
    h[d] = makeHalo(hl, g[d])
    h[d].gpuFlagsExcl {gmGpuWrite}
    h[d].gpuFlagsIncl {gmCpuWriteOnce}
    g[d].gpuFlagsExcl {gmGpuWrite}
    g[d].gpuFlagsIncl {gmCpuWriteOnce}
  toc "makeHalo"
  #var p = newSeq[typeof g[0]](6)
  #for i in 0..<6:
  #  p[i] = g[0].newOneOf
  #threads:
  #  for i in 0..<6:
  #    p[i] := 0
  var pl = newSeq[float](6)
  var gs = newGpuSum[array[6,float]](lo.nSites)
  pushGpuMemTag("testPlaq")
  toc "create fields"
  proc gpuSite(x: GpuField): auto =
    for i in gpuSites(x): return x[i]
  for nreps in [2,10]:
    resetTimers()
    for rep in 0..<nreps:
      tic "rep"
      for d in 0..<nd:
        h[d].update hm[d], comm
      toc "update"
      when false:
        threads:
          for i in g[0]:
            var k = 0
            for mu in 1..<4:
              let n0 = hl.neighborFwd[mu][i]
              for nu in 0..<mu:
                let n1 = hl.neighborFwd[nu][i]
                let a = g[mu][i] * h[nu][n0]
                let b = g[nu][i] * h[mu][n1]
                p[k][i] += a.adj * b
                inc k
      else:
        onGpu(lo):
          template g(i:int):auto = h[i].field
          var tpl: array[6,float]
          #var tpl: array[6,typeof redot(g(0).gpuSite,g(0).gpuSite)]
          for s in gpuSites(g(0)):
            var k = 0
            for mu in 1..<4:
              let smu = hl.nbrFwd(mu, s)
              for nu in 0..<mu:
                let snu = hl.nbrFwd(nu, s)
                let a = g(mu)[s] * h[nu][smu]
                let b = g(nu)[s] * h[mu][snu]
                #let a = h[1][s]
                #let b = h[1][s]
                tpl[k] += redot(a, b).simdSum
                #tpl[k] += redot(a, b)
                inc k
          gs.reduce tpl
          #var tplf: array[6,float]
          #for k in 0..<6: tplf[k] = tpl[k].simdSum
          #gs.reduce tplf
      let nc = g[0][0].getNc
      let mm = nc*nc*(8*nc-2)
      let rd = 8*nc*nc
      toc("plaq",flops=lo.nSites*6*(2*mm+rd))
  #toc "p"
  #threads:
  for k in 0..<6:
    #pl[k] = p[k].trace.re
    pl[k] = gs.value[k]
  #toc "pl"
  rankSum pl
  let vf = 1.0/(g[0][0].nRows*lo.physVol)
  let ph = pl * vf
  let pp = 6.0 * g.plaq
  let d = ph - pp
  echo ph
  echo d
  echo "norm2 diff: ", sum(d*d)
  #echo pl * vf
  #echo 6.0 * g.plaq
  echo dumpGpuMem()

when isMainModule:
  qexInit()
  tic("main")
  var defaultLat = @[4,4,4,4]
  defaultSetup()
  let nd = lo.nDim
  var seed = 987654321'u
  #var rng = newRngField(lo, RngMilc6, seed)
  var rng = newRngField(lo, MRG32k3a, seed)
  g.gaussian rng
  #g.unit
  toc "gaussian"
  #var r0 = lo.Real()
  #var cv1 = lo.ColorVector()
  #var cv2 = lo.ColorVector()
  echo 6.0 * g.plaq
  toc "plaq"
  #cv0.gaussian rng
  resetTimers()
  testPlaq(g)
  echoProf()
  qexFinalize()
