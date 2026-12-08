import qex
import physics/qcdTypes
import backend/[accel,cpugpu,cgfield]
import bench/commonBench
import parseUtils
import std/[algorithm, nativesockets, hashes, sets, tables]
import sequtils, strutils
import comms/[halo,gather,qmp,commsQmp]
import base/hyper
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
  when F.V == L and not backendIsGpu:  # a whole SIMD site; a device reads lanes also with V = 1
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
  SendPart* = enum  ## the send slots pack and start take
    spAll
    spMsg  ## those of the messages
    spPeer  ## those stored into device memory of this host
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
    ## The slots of the messages come first, nsm of them.  pack and start
    ## take them alone with spMsg and the other slots with spPeer, so that
    ## the messages travel while the kernels store into the peers.
    ##
    ## With sites, on the CPU backend, rbuf holds halo sites in the layout
    ## of a field, for kernels that compute on SIMD vectors: the halo sites
    ## with a received lane (haloSites), nrecv their lanes.  Their lanes that
    ## copy sites of this rank are send slots as well, so sendSite and pack
    ## fill them, and wait copies the received lanes in from the buffer of
    ## the messages.
    ne*, n*, v*: int  # reals per site, local sites, lanes
    nsend*, nrecv*, nslot*: int  # send slots, receive positions, slots per site at most
    nsm*: int  # send slots of the messages, the first ones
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
    msg: QMP_msghandle_t  # the receives and the sends of the messages, declared once
    flg: QMP_msghandle_t  # the sends of the flags to the peers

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
  ex.rmsg = gm.rmsginfo
  ex.rpeer.newSeq(ex.rmsg.len)
  var sp = newSeq[bool](gm.smsginfo.len)  # the send messages of gm to peers
  when ipc:
    var host = newSeq[float](c.size)  # host name hash of each rank
    # 52 bits, exact in float64: a collision would map a remote rank as a peer
    host[c.rank] = float(hash(getHostname()) and ((1 shl 52) - 1))
    c.allReduce(addr host[0], c.size)
    for i, m in gm.smsginfo: sp[i] = haloIpc and host[m.rank] == host[c.rank]
    for i, m in ex.rmsg: ex.rpeer[i] = haloIpc and host[m.rank] == host[c.rank]
    toc("hosts")
  var sidx: seq[int32]  # the send slots: those of the messages, then those of the peers
  for p in [false, true]:
    for i, m in gm.smsginfo:
      if sp[i] == p:
        ex.smsg.add MsgInfo(rank: m.rank, start: int32 sidx.len, count: m.count)
        ex.speer.add p
        sidx.add gm.sidx[int(m.start) ..< int(m.start + m.count)]
    if not p: ex.nsm = sidx.len
  let sb = blockStarts(ex.smsg, v)
  let rb = blockStarts(gm.rmsginfo, v)
  if blocks: ex.nrecv = int rb[^1]
  template soff(i: int): int = (if blocks: ne*int(sb[i]) else: ne*int(ex.smsg[i].start))  # message i in sbuf
  template roff(i: int): int = (if blocks: ne*int(rb[i]) else: ne*int(gm.rmsginfo[i].start))  # message i in rbuf
  template mlen(m: MsgInfo): int = (if blocks: ne*((int(m.count) + v - 1) div v * v) else: ne*int(m.count))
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
  when ipc:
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
  var hs, hf: seq[QMP_msghandle_t]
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
    let h = QMP_comm_declare_send_to(qc, mm, cint m.rank, 0)
    if ex.speer[i]: hf.add h else: hs.add h
  if hs.len > 0: ex.msg = QMP_declare_multiple(addr hs[0], cint hs.len)
  if hf.len > 0: ex.flg = QMP_declare_multiple(addr hf[0], cint hf.len)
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

template packAt*(si, sd, st: untyped; ne, ns, v, t: int; f: untyped; nf = ne; k0 = 0) =
  ## Stores real t of the ns send slots from k0 of f, component t div ns of
  ## slot k0 + t mod ns, inside a kernel.  f has nf reals per site.
  let c = t div ns
  let k = k0 + t - c*ns
  let j = int si[k]
  sd[k][c*int st[k]] = f[((j div v)*nf + c)*v + j mod v]

proc pack*[T](ex: GpuHaloEx[T], f: ptr UncheckedArray[T]; nf = ex.ne; part = spAll) =
  ## Stores the send slots of f, a field of nf reals per site whose first
  ## ex.ne go; returns before the kernel completes, start waits for it.
  let ne = ex.ne
  let v = ex.v
  let k0 = if part == spPeer: ex.nsm else: 0
  let ns = (if part == spMsg: ex.nsm else: ex.nsend) - k0
  let si = ex.sidx
  let sd = ex.sdst
  let st = ex.sstr
  onGpuQueue(ne*ns):
    for t in gpuRange(ne*ns): packAt(si, sd, st, ne, ns, v, t, f, nf, k0)

proc start*[T](ex: GpuHaloEx[T]; part = spAll) =
  ## Starts the receives and sends after the queued kernels storing the
  ## slots complete; MPI reads the device buffers directly.  spMsg starts
  ## the receives and the messages, spPeer the flags to the peers.  Without
  ## messages nothing waits, so that the kernels of a rank without
  ## neighbors queue up.
  if ex.mems.len > 0:
    gpuWaitAsync()
    if part != spPeer and not ex.msg.isEmpty: discard QMP_start(ex.msg)
    if part != spMsg and not ex.flg.isEmpty: discard QMP_start(ex.flg)
    ex.busy = true

proc wait*[T](ex: GpuHaloEx[T]; sync = true) =
  ## Waits for the messages; with sync and no messages, for the queued
  ## kernels instead, so that the host may read what they wrote.
  ## With sites, copies the received lanes into the halo, once per start.
  if ex.mems.len > 0:
    if not ex.msg.isEmpty: discard QMP_wait(ex.msg)
    if not ex.flg.isEmpty: discard QMP_wait(ex.flg)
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
    if not ex.msg.isEmpty: QMP_free_msghandle(ex.msg)
    if not ex.flg.isEmpty: QMP_free_msghandle(ex.flg)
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

# The box of a rank: the sites its kernels compute on and their neighbors
# within one step in every direction, corners included, in the kernel
# indices of one of two forms.
#   lanes (L = 1: devices, the CPU with -d:gpuSimd=false or V = 1; laneBox):
#     the local lanes, then each site of another rank in reach, once, at
#     n + p for its position p in the receive buffer of a GpuHaloEx with
#     blocks.
#   SIMD sites (L = V > 1, the CPU backend; siteBox): QEX's extended outer
#     lattice of width 1.  Computing halo sites lie outside the local range
#     in split directions only and hold lanes of other ranks, and lanes of
#     this rank where a split direction is vectorized; copies lie outside in
#     an unsplit direction and hold the lattice sites of one box site with
#     the lanes permuted.
# An exchanged field (the links) has every halo site filled by its exchange;
# with SIMD sites the exchange fills the computing halo sites, then fill the
# copies.
# A field that kernels compute on the box is computed on ord; then fill gives
# the lanes that hold a site computed at another lane its value (mix: the
# lanes of this rank, and with two vectorized split directions sites of
# other ranks held twice; computed in place they would miss the neighbors
# beyond the edge of the extended lattice) and the copies their sources.

type
  GpuBox*[L: static int] = object
    ## The box in kernel indices SiteV[L]: local sites 0..<n, then halo sites
    ## up to nb.  Plain data for kernels.
    nd*, n*, nb*: int
    t*: ptr UncheckedArray[int32]  # [2 nd][nb]: x+mu, then x-mu; -1 outside the box
    ord*: ptr UncheckedArray[int32]  # what kernels compute on, in kernel order: L = 1 sub-groups of 16 lanes, L = V sites
    nc*: int  # entries of ord
    own*: ptr UncheckedArray[int8]  # L = V: the site holds a site of this rank
    cpy*: ptr UncheckedArray[int32]  # L = V: [ncpy][3] (halo site, source, xor of the lanes)
    mix*: ptr UncheckedArray[int32]  # L = V: [nmix][2] (box lane, lane that computes its site) in computing halo sites
    ncpy*, nmix*: int

proc nbrFwd*[L: static int](b: GpuBox[L]; mu: int; e: SiteV[L]): SiteV[L] =
  ## x+mu of box site e, invalid outside the box
  SiteV[L](int b.t[mu*b.nb + e[]])
proc nbrBck*[L: static int](b: GpuBox[L]; mu: int; e: SiteV[L]): SiteV[L] =
  ## x-mu of box site e, invalid outside the box
  SiteV[L](int b.t[(b.nd + mu)*b.nb + e[]])
template valid*(e: SiteV): bool = e[] >= 0
template owns*[L: static int](b: GpuBox[L]; e: SiteV[L]): bool =
  ## box site e holds a site of this rank
  when L == 1: e[] < b.n else: b.own[e[]] != 0

proc free*(b: var GpuBox) =
  for p in [pointer b.t, b.ord, b.own, b.cpy, b.mix]:
    if p != nil: gpuFree(p)
  b = default(typeof b)

proc checkReach(lo: Layout) =
  ## A box holds each site once: with a local extent 1 in a direction split
  ## over 2 ranks, x-1 and x+1 would be one site of the other rank.
  for d in 0..<lo.nDim:
    if lo.rankGeom[d] == 2 and lo.localGeom[d] == 1:
      raise newException(ValueError, "box: local extent 1 in a direction split over 2 ranks")

proc laneBox*[V: static int](lo: Layout[V]): tuple[b: GpuBox[1]; gm: GatherMap; rev: seq[SendList]] =
  ## The box of lanes of lo.  Exchanges of fields of lo with blocks on gm
  ## receive its halo; rev sends each halo lane back to its owner.  ord: the
  ## sub-groups of 16 box lanes, the local ones by tiles of 4 outer sites in
  ## each dimension but the last, whole in it, lexicographic in a tile, then
  ## those of the halo: the kernels read the links at the neighbors of a site
  ## again while they are in the L2 cache, also those of the other parity,
  ## which qlayout keeps in the other half.  Collective.
  tic("laneBox")
  checkReach(lo)
  let nd = lo.nDim
  let n = lo.nSites
  var b0, be = newSeq[int](nd)  # box origin and extent in local coordinates
  var nbox = 1
  for d in 0..<nd:
    let sp = lo.rankGeom[d] > 1
    b0[d] = if sp: -1 else: 0
    be[d] = lo.localGeom[d] + (if sp: 2 else: 0)
    nbox *= be[d]
  var bi = newSeq[int32](nbox)  # box index of each box site, lexicographic in be
  var rl: seq[RecvList]
  var x, y = newSeq[int](nd)
  var nr = 0
  for k in 0..<nbox:
    var t = k
    var loc = true
    for d in 0..<nd:
      x[d] = b0[d] + t mod be[d]
      t = t div be[d]
      loc = loc and x[d] >= 0 and x[d] < lo.localGeom[d]
      y[d] = (lo.coordmin[d] + x[d] + lo.physGeom[d]) mod lo.physGeom[d]
    let ri = lo.rankIndex(y)
    if loc:
      bi[k] = int32 ri.index
    else:
      rl.add RecvList(didx: int32 nr, srank: int32 ri.rank, sidx: int32 ri.index)
      bi[k] = int32(-1 - nr)
      inc nr
  let gm = lo.comm.makeGatherMap(rl)
  let rp = recvPos(gm, V)
  var pos = newSeq[int32](nr)
  for k, d in gm.rdest: pos[d] = rp[k]
  for k in 0..<nbox:
    if bi[k] < 0: bi[k] = int32(n) + pos[-1 - bi[k]]
  var rev: seq[SendList]
  for r in rl: rev.add SendList(sidx: int32(n) + pos[r.didx], drank: r.srank, didx: r.sidx)
  let nb = n + int blockStarts(gm.rmsginfo, V)[^1]
  var nbr = newSeq[int32](2*nd*nb)
  for k in 0..<nbr.len: nbr[k] = -1
  for k in 0..<nbox:
    var t = k
    for d in 0..<nd:
      x[d] = t mod be[d]
      t = t div be[d]
    for mu in 0..<nd:
      for fb in 0..1:
        for d in 0..<nd: y[d] = x[d]
        y[mu] += 1 - 2*fb
        if lo.rankGeom[mu] == 1: y[mu] = (y[mu] + be[mu]) mod be[mu]
        if y[mu] >= 0 and y[mu] < be[mu]:
          var l = 0
          for d in countdown(nd-1, 0): l = l*be[d] + y[d]
          nbr[(fb*nd + mu)*nb + bi[k]] = bi[l]
  toc("table")
  let og = lo.outerGeom
  var ks = newSeq[(int, int, int)]((nb + 15) div 16)
  for g in 0..<ks.len:
    var t, w = 0
    if 16*g < n:
      for d in countdown(nd-1, 0):
        let e = if d == nd-1: og[d] else: min(4, og[d])
        let c = (lo.coords[d][16*g] - lo.coordmin[d]) mod og[d]
        t = t*((og[d] + e - 1) div e) + c div e
        w = w*e + c mod e
    else:
      t = int.high
    ks[g] = (t, w, g)
  ks.sort
  var od = newSeq[int32](ks.len)
  for k, s in ks: od[k] = int32 s[2]
  toc("order")
  (GpuBox[1](nd: nd, n: n, nb: nb, t: nbr.toDevice, ord: od.toDevice, nc: od.len), gm, rev)

proc siteBox*[V: static int](hl: HaloLayout[Layout[V]]): tuple[b: GpuBox[V]; hm: HaloMap[Layout[V]]; rev: seq[SendList]] =
  ## The box of SIMD sites on hl, the extended outer lattice of width 1 both
  ## ways in every direction, for the CPU backend with V > 1.  Halo.update
  ## with hm fills the computing halo sites of an exchanged field, then fill
  ## the copies; rev sends the lanes that compute sites of other ranks back
  ## to their owners, each site once.  ord: the local sites, then the
  ## computing halo sites.  Collective.
  tic("siteBox")
  let lo = hl.lo
  checkReach(lo)
  static: doAssert V > 1, "siteBox: one lane per site takes laneBox"
  for d in 0..<lo.nDim:  # wider halos would put sites of reach 2 in ord and rev, which hm never fills
    if hl.offset[d] != 1 or int(hl.outerExt[d]) != lo.outerGeom[d] + 2:
      raise newException(ValueError, "siteBox: a HaloLayout of width 1 both ways")
  let nd = lo.nDim
  let rank = lo.myrank
  var x, w = newSeq[int32](nd)
  var vo = newSeq[seq[int32]](V)  # lane k of extended site x holds the lattice site x + vo[k]
  let i0 = hl.index[hl.offset.lexIndex(hl.outerExt)]
  for k in 0..<V:
    lo.coord(x, V*i0 + k)
    vo[k] = x - hl.offset
  proc rankIdx(x: seq[int32]; k: int): tuple[rank, index: int] =
    var y = x + vo[k]
    for d in 0..<nd: y[d] = int32((int(y[d]) + lo.physGeom[d]) mod lo.physGeom[d])
    lo.rankIndex(y)
  var od = newSeq[int32](hl.nOut)
  var own = newSeq[int8](hl.nExt)
  for i in 0..<hl.nOut:
    od[i] = int32 i
    own[i] = 1
  var cpy, mix: seq[int32]
  var rev: seq[SendList]
  var at = initTable[tuple[rank, index: int], int32]()  # lane of a computing halo site that computes a site of another rank
  var dup: seq[(int32, tuple[rank, index: int])]
  for i in hl.nOut..<hl.nExt:
    x.lexCoord(hl.lex[i], hl.outerExt)
    var moved = false
    for d in 0..<nd:  # w: x wrapped into the local range in the unsplit directions
      w[d] = x[d]
      if lo.rankGeom[d] == 1:
        let og = int32 lo.outerGeom[d]
        w[d] = (x[d] - hl.offset[d] + og) mod og + hl.offset[d]
        moved = moved or w[d] != x[d]
    if not moved:
      od.add int32 i
      for k in 0..<V:
        let ri = rankIdx(x, k)
        # The lane computes its site if the site lies outside the local range
        # in every direction in which x does.  Else some of its neighbors lie
        # beyond the edge of the extended lattice, and it takes the value of
        # the lane that computes the site (mix): a local lane for a site of
        # this rank; with two vectorized split directions a site of another
        # rank lies in two computing halo sites.
        var inner = false
        for d in 0..<nd:
          if x[d] < hl.offset[d] or x[d] >= hl.offset[d] + lo.outerGeom[d]:
            let p = (int(x[d] + vo[k][d]) - lo.coordmin[d] + 2*lo.physGeom[d]) mod lo.physGeom[d]
            inner = inner or p < lo.localGeom[d]
        if ri.rank == rank:
          mix.add [int32(V*i + k), int32 ri.index]
          own[i] = 1
        elif inner:
          dup.add (int32(V*i + k), ri)
        else:
          at[ri] = int32(V*i + k)
          rev.add SendList(sidx: int32(V*i + k), drank: int32 ri.rank, didx: int32 ri.index)
    else:
      let s = hl.index[w.lexIndex(hl.outerExt)]
      let a = rankIdx(x, 0)
      var p = 0  # lane 0 of i is lane p of s, lane k is lane k xor p
      for k in 0..<V:
        if rankIdx(w, k) == a: p = k
      cpy.add [int32 i, s, int32 p]
  for (e, ri) in dup: mix.add [e, at[ri]]
  for c in 0..<cpy.len div 3: own[cpy[3*c]] = own[cpy[3*c+1]]
  toc("classes")
  var t = newSeq[int32](2*nd*hl.nExt)
  for mu in 0..<nd:
    for i in 0..<hl.nExt:
      t[mu*hl.nExt + i] = hl.neighborFwd[mu][i]
      t[(nd + mu)*hl.nExt + i] = hl.neighborBck[mu][i]
  # The steps within reach in the split directions, each component -1, 0 or
  # 1: they reach the computing halo sites.  The copies take their lanes
  # from box sites (fill), not through the messages again.
  var offs: seq[seq[int32]]
  var nk = 1
  for d in 0..<nd: nk *= 3
  for k in 0..<nk:
    var o = newSeq[int32](nd)
    var r = k
    var sp = true
    for d in 0..<nd:
      o[d] = int32(r mod 3 - 1)
      r = r div 3
      sp = sp and (o[d] == 0 or lo.rankGeom[d] > 1)
    if sp and o != newSeq[int32](nd): offs.add o
  let hm = hl.makeHaloMap(lo.comm, offs)
  toc("halo map")
  (GpuBox[V](nd: nd, n: hl.nOut, nb: hl.nExt, t: t.toDevice, ord: od.toDevice, nc: od.len,
             own: own.toDevice, cpy: cpy.toDevice, mix: mix.toDevice, ncpy: cpy.len div 3, nmix: mix.len div 2),
   hm, rev)

proc fill*[L, V: static int; T](b: GpuBox[L]; x: GpuFields[V,T]; nf: int) =
  ## After a kernel computed the nf fields of x on ord: with SIMD sites, the
  ## lanes of mix get their values, then the copies their sources, in a
  ## threads block of its own.  Nothing for lanes.
  when L > 1 and not backendIsGpu:
    type R = numberType(T)
    let nr = sizeof(T) div (V*sizeof(R))  # reals of a lane
    let f = cast[ptr UncheckedArray[R]](x.f.d.p)
    let s = cast[ptr UncheckedArray[T]](x.f.d.p)
    let st = x.st
    let mx = b.mix
    let nm = b.nmix
    let cp = b.cpy
    let nc = b.ncpy
    threads:
      tfor j, 0..<nm*nf:  # lane by lane: threads may share a site
        let q = j div nm
        let d = int mx[2*(j - q*nm)]
        let l = int mx[2*(j - q*nm) + 1]
        let od = (q*st + d div V)*nr*V + d mod V
        let ol = (q*st + l div V)*nr*V + l mod V
        for c in 0..<nr: f[od + c*V] = f[ol + c*V]
      threadBarrier()
      tfor j, 0..<nc*nf:
        let q = j div nc
        let k = j - q*nc
        setLanes(s[q*st + cp[3*k]], s[q*st + cp[3*k+1]], cp[3*k+2])

type
  GpuHalos*[V: static int; T] = object
    ## The 4 link fields of one allocation, f.n outer sites each, with the
    ## halo storage of each: x[mu] is the view of direction mu with its halo.
    f*: GpuField[V,T]  # direction 0
    h*: array[4, ptr UncheckedArray[T]]
    nh*: int  # outer sites of a halo
  GpuHaloView*[V: static int; T] = object
    ## A field of n outer sites at f with its halo at h: outer site i < n at
    ## f[i], i >= n at h[i-n].  Three members, as kernels build it at every
    ## x[mu][e] of GpuHalos.
    f*, h*: ptr UncheckedArray[T]
    n*: int

template `[]`*[V: static int; T](x: GpuHalos[V,T]; mu: int): GpuHaloView[V,T] =
  ## the view of direction mu; its halo by selects, without an array that a
  ## kernel would index at run time
  GpuHaloView[V,T](f: cast[ptr UncheckedArray[T]](cast[int](x.f.d.p) + mu*x.f.d.n*sizeof(T)),
                   h: (if mu == 0: x.h[0] elif mu == 1: x.h[1] elif mu == 2: x.h[2] else: x.h[3]),
                   n: x.f.d.n)

template `[]`*[V: static int; T; L: static int](x: GpuHaloView[V,T]; e: SiteV[L]): untyped =
  ## site e: a whole SIMD site with V = L on the CPU backend, else a lane
  when V == L and not backendIsGpu:
    cast[ptr T](if e[] < x.n: cast[int](x.f) + e[]*sizeof(T) else: cast[int](x.h) + (e[] - x.n)*sizeof(T))[]
  else:
    # the pointer in a local: icx (OpenMP offload) rejects the address of a
    # member of `*(T*)(i)` or `((T*)(i))[0]` in a target region ("expected
    # addressable lvalue in 'map' clause")
    (let hvP = cast[ptr T](if e[] div V < x.n: cast[int](x.f) + (e[] div V)*sizeof(T)
                           else: cast[int](x.h) + (e[] div V - x.n)*sizeof(T));
     hvP[][asSimd(e[] mod V)])

proc fill*[L, V: static int; T](b: GpuBox[L]; h: GpuHalos[V,T]) =
  ## After Halo.update of the 4 fields of h with the map of siteBox, which
  ## fills the computing halo sites: with SIMD sites, the copies get their
  ## sources, in a threads block of its own.  Nothing for lanes.
  when L > 1 and not backendIsGpu:
    let cp = b.cpy
    let nc = b.ncpy
    threads:
      tfor j, 0..<4*nc:
        let mu = j div nc
        let k = j - mu*nc
        let x = h[mu]
        setLanes(x[SiteV[L](int cp[3*k])], x[SiteV[L](int cp[3*k+1])], cp[3*k+2])

template planeSite(i: untyped; np: int; od, q, k: untyped) =
  ## field q of np and box lane k of thread i: the np fields of the 16 lanes
  ## of sub-group od[i div (16 np)] in consecutive sub-groups, which then run
  ## close in time and share the loads of their neighbors in the caches, each
  ## sub-group still loading 16 consecutive lanes
  let psB = i div (16*np)
  let psR = i - psB*(16*np)
  let q = psR div 16
  let k = 16*int(od[psB]) + psR - q*16

# Lanes on the CPU backend: a host thread takes whole groups of 16 indices,
# 16 lanes of one field, as a lane store reads and rewrites its whole SIMD
# vector; on a device each thread one index.

template forBox*[L: static int](b: GpuBox[L]; np: int; q, e, body: untyped) =
  ## A kernel of body for the np fields q at each box site e of ord.  Lanes:
  ## one (q, lane) per thread in sub-groups of 16, the np fields of 16 lanes
  ## in consecutive sub-groups, in the order of ord; SIMD sites: each site of
  ## ord, then its np fields.  Body reads the neighbors of e through b, which
  ## the launch captures.
  block:
    let fbO = b.ord
    when L == 1:
      let fbN = b.nb
      let fbM = np*16*b.nc
      onGpu(fbM, 16):
        when backendIsGpu:
          for fbI in gpuRange(fbM):
            planeSite(fbI, np, fbO, q, fbK)
            if fbK < fbN:
              let e = SiteV[1](fbK)
              body
        else:
          for fbG in gpuRange(fbM div 16):
            for fbL in 0..<16:
              planeSite(16*fbG + fbL, np, fbO, q, fbK)
              if fbK < fbN:
                let e = SiteV[1](fbK)
                body
    else:
      let fbC = b.nc
      onGpu(fbC):
        for fbI in gpuRange(fbC):
          let e = SiteV[L](int fbO[fbI])
          for q in 0..<np: body

template forLocal*[L: static int](b: GpuBox[L]; np: int; q, e, body: untyped) =
  ## A kernel of body for the np fields q at each local site e, in the order
  ## of forBox.
  block:
    let flN = b.n
    when L == 1:
      let flO = b.ord
      let flM = np*16*((flN + 15) div 16)  # the local sub-groups come first in ord
      onGpu(flM, 16):
        when backendIsGpu:
          for flI in gpuRange(flM):
            planeSite(flI, np, flO, q, flK)
            if flK < flN:
              let e = SiteV[1](flK)
              body
        else:
          for flG in gpuRange(flM div 16):
            for flL in 0..<16:
              planeSite(16*flG + flL, np, flO, q, flK)
              if flK < flN:
                let e = SiteV[1](flK)
                body
    else:
      onGpu(flN):
        for flI in gpuRange(flN):
          let e = SiteV[L](flI)
          for q in 0..<np: body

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
