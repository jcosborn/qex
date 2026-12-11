import math
import base/basicOps  # getOptimPragmas: gpuCall for the draws in kernels
getOptimPragmas()
import comms/qmp
import maths/types
import simd/simdWrap

# RNG from MILC version 6
# C language random number generator for parallel processors
# exclusive or of feedback shift register and integer congruence
# generator.  Use a different multiplier on each generator, and make sure
# that fsr is initialized differently on each generator.


type
  RngMilcKind* = enum
    rmkV6, rmkFuel
  RngMilcV*[RMK: static RngMilcKind] = object
    r0, r1, r2, r3, r4, r5, r6: uint32
    icState, multiplier: uint32
    when RMK == rmkFuel:
      # for Gaussian
      iset: int32
      gset: float
  RngMilcV6* = RngMilcV[rmkV6]
  RngFuel* = RngMilcV[rmkFuel]
when defined(FUELCompat):
  type RngMilc6* = RngFuel
else:
  type RngMilc6* = RngMilcV6

template isWrapper*(x: RngMilcV): bool = false
template isWrapper*(x: typedesc[RngMilcV]): bool = false
template has*(x: typedesc[RngMilcV], y: typedesc): bool = y is RngMilcV
template numberType*(x: RngMilcV): typedesc = uint32
template numberType*(x: typedesc[RngMilcV]): typedesc = uint32
template simdLength*(x: typedesc[RngMilcV]): untyped = 1
template getNc*(x: RngMilcV): untyped = 0
template getNs*(x: RngMilcV): untyped = 0
template `:=`*(x: RngMilcV, y: RngMilcV) =
  x = y
template `:=`*(x: RngMilcV, y: Indexed) =
  x := y[]
template `[]`*(x: RngMilcV, y: Simd): untyped = x
template `[]=`*(x: RngMilcV, y: Simd, z: typed) =
  x := z

proc `$`*(x:RngMilcV6):string =
  result = "RngMilc6 r:[ " & $x.r0
  result &= " " & $x.r1
  result &= " " & $x.r2
  result &= " " & $x.r3
  result &= " " & $x.r4
  result &= " " & $x.r5
  result &= " " & $x.r6
  result &= " ]  icState: " & $x.icState & " multiplier: " & $x.multiplier
proc `$`*(x:RngFuel):string =
  result = "RngFuel r:[ " & $x.r0
  result &= " " & $x.r1
  result &= " " & $x.r2
  result &= " " & $x.r3
  result &= " " & $x.r4
  result &= " " & $x.r5
  result &= " " & $x.r6
  result &= " ]  icState: " & $x.icState & " multiplier: " & $x.multiplier
  result &= " iset: " & $x.iset & " gset: " & $x.gset

const
  INDX1 = 69607'u32
  INDX2 = 8'u32
  ADDEND = 12345'u32
  MASK = 0x00FFFFFF'u32
  NUMINTS = 0x01000000'u32
  SCALE = 1.0'f32 / 0x01000000.float32
  #SCALE1 = 1.0'f32 / MASK.float32

template maxInt*(x: RngMilcV): int = int(MASK)
template maxInt*(x: typedesc[RngMilcV]): int = int(MASK)
template high*(x: RngMilcV): uint = uint(MASK)
template high*(x: typedesc[RngMilcV]): uint = uint(MASK)
template numInts*(x: RngMilcV): int = int(NUMINTS)
template numInts*(x: typedesc[RngMilcV]): int = int(NUMINTS)

# Try to strictly follow QLA_seed_random.c
proc seedX(prn: var RngFuel; seed0,index: int32) =
  const
    INDX1 = 69607'i32
    INDX2 = 8'i32
    ADDEND = 12345'i32
    MASK = 0x00FFFFFF'i32
  ## Seed the generator
  ## "index" selects which random number generator - which multiplier
  var seed = seed0
  template set(x: uint32) =
    seed = (INDX1 + INDX2 * index) * seed + ADDEND
    x = cast[uint32]((seed shr 8) and MASK)
  set(prn.r0)
  set(prn.r1)
  set(prn.r2)
  set(prn.r3)
  set(prn.r4)
  set(prn.r5)
  set(prn.r6)
  seed = (INDX1 + INDX2 * index) * seed + ADDEND
  prn.icState = seed.uint32
  prn.multiplier = uint32(100005'i32 + 8'i32 * index)
  prn.iset = 1
  prn.gset = 0
proc seedX(prn: var RngFuel; seed0,index: uint32) = seedX(prn, seed0.int32, index.int32)

proc seedX(prn: var RngMilcV6; seed0,index: uint32) =
  ## Seed the generator
  ## "index" selects which random number generator - which multiplier
  var seed = seed0
  template set(x: uint32) =
    seed = (INDX1 + INDX2 * index) * seed + ADDEND
    x = (seed shr 8) and MASK
  set(prn.r0)
  set(prn.r1)
  set(prn.r2)
  set(prn.r3)
  set(prn.r4)
  set(prn.r5)
  set(prn.r6)
  seed = (INDX1 + INDX2 * index) * seed + ADDEND
  prn.icState = seed
  prn.multiplier = 100005'u32 + 8'u32 * index
  #prn.addend = 12345
  #prn.scale = 1.0 / float32(0x01000000)

proc seedIndep*(prn: var RngMilcV; sed,index: auto) =
  seedX(prn, sed.uint32, index.uint32)
proc seed*(prn: var RngMilcV; sed,index: auto) =
  ## The seed `sed` is broadcasted from rank 0.
  ## For independent seeding, use `seedIndep`.
  var ss = sed
  QMP_broadcast(ss.addr, sizeof(ss).csize_t)
  seedIndep(prn, ss, index)

func nextI(prn: var RngMilcV): uint32 {.gpuCall.} =
  ## internal routine to return next value
  let t = (((prn.r5 shr 7) or (prn.r6 shl 17)) xor
      ((prn.r4 shr 1) or (prn.r5 shl 23))) and MASK
  prn.r6 = prn.r5
  prn.r5 = prn.r4
  prn.r4 = prn.r3
  prn.r3 = prn.r2
  prn.r2 = prn.r1
  prn.r1 = prn.r0
  prn.r0 = t
  let s = prn.ic_state * prn.multiplier + ADDEND
  prn.icState = s
  result = t xor ((s shr 8) and MASK)
#func nextI(prn: var RngMilcV): uint32 {.gpuCall.} =
#  while result == 0:
#    result = nextI0(prn)

func skip*(prn: var RngMilcV, c = 1) =
  for i in 1..c:
    discard prn.nextI

proc integer*(prn: var RngMilcV): int =
  ## Return random integer from 0 to maxInt
  result = int prn.nextI

proc next*(prn: var RngMilcV): uint =
  ## Return random integer from 0 to maxInt
  result = uint prn.nextI

proc uniform*(prn: var RngMilcV): float32 {.gpuCall.} =
  ## Return random number uniform on [0,1)
  ## The choice of including endpoints may vary among different RNGs
  let i = prn.nextI
  result = SCALE * float32(i)

proc gaussian*(prn: var RngMilcV6): float32 {.gpuCall.} =
  ## Gaussian normal deviate
  ## Probability distribution exp( -x\*x/2 ), so < x^2 > = 1
  const TINY = 9.999999999999999e-308
  # The draw is r cos(p) rounded to float32.  Inlined into double arithmetic,
  # clang 23 and 24 with -ffast-math drop that rounding where they may
  # contract, and the draws change in the 8th digit: no contraction in here.
  {.emit: "{\n#ifdef __clang__\n#pragma STDC FP_CONTRACT OFF\n#endif".}
  var v = float prn.uniform
  #while v == 0.0:
  #  v = prn.uniform
  var p = prn.uniform * 2.0 * PI
  var r = sqrt(-2.0 * ln(v+TINY))
  result = r * cos(p)
  {.emit: "}".}

proc gaussian*(prn: var RngFuel): float32 =
  ## Gaussian normal deviate
  ## Probability distribution exp( -x\*x/2 ), so < x^2 > = 1
  if prn.iset != 0:
    prn.iset = 0
    var v1,v2,rsq: float
    while true:
      v1 = float(prn.uniform)
      v2 = float(prn.uniform)
      v1 = 2.0 * v1 - 1.0
      v2 = 2.0 * v2 - 1.0
      rsq = v1 * v1 + v2 * v2
      if not ((rsq >= 1.0) or (rsq == 0.0)): break
    var fac = sqrt(-2.0 * ln(rsq) / rsq )
    prn.gset = v1 * fac
    result = v2 * fac
  else:
    prn.iset = 1
    result = prn.gset

# Only needed for non-vectorized RNGs.
template gaussian*(x: var auto, r: MaskedObj[RngMilcV]) =
  mixin gaussian
  gaussian(x, r[])

when isMainModule:
  import qex
  qexInit()

  var sed = intParam("seed", 987654321)
  var nu = intParam("nu", 10)
  var ng = intParam("ng", 10)
  installHelpParam()
  var s: RngMilc6

  echo "uniform"
  s.seed(1, sed)
  if nu < 0:
    var n = 0
    while true:
      let x = s.uniform
      inc n
      if x==0.0 or x==1.0:
        echo n, " ", x
        #break
  else:
    for i in 1..nu:
      echo i, "\t", s.uniform

  echo "gaussian"
  s.seed(1, sed)
  if ng < 0:
    var n = 0
    while true:
      let x = s.gaussian
      inc n
      if x==0.0 or abs(x)>=10.0:
        echo n, " ", x
        #break
  else:
    for i in 1..ng:
      echo i, "\t", s.gaussian

  qexFinalize()
