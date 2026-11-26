import os, strUtils, seqUtils

# Configure, make and the nimble tasks all include this file.
when (NimMajor, NimMinor, NimPatch) < (2, 2, 12):
  {.error: "QEX requires Nim 2.2.12 or later, found " & NimVersion &
           "; build/installNim stable installs the current release".}

var
  nimcache = getCurrentDir() / "nimcache"
  buildVerbosity = 1

  ccType = "gcc"
  ccDef = "cc"

  cc = "gcc"
  cflagsAlways = ""
  cflagsDebug = ""
  cflagsSpeed = ""
  ld = cc
  ldflags = cflagsAlways

  cpp = "g++"
  cppflagsAlways = ""
  cppflagsDebug = ""
  cppflagsSpeed = ""
  ldpp = cpp
  ldppflags = cppflagsAlways

#  ompflags = ""

  simd = ""
  vlen = 8

  qmpDir = ""
  qioDir = ""

  qudaDir = ""
  cudaLibDir = ""
  cudaMathLibDir = ""
  nvhpcDir = ""
  primmeDir = ""
  chromaDir = ""
  gridDir = ""

  envs = newSeq[string]()
  nimargs = newSeq[string]()

# not currently exposed
  FUELCompat = false


type
  flagsOpts* = object
    debug*: bool
proc newFlagsOpts*(): flagsOpts = discard

proc getNimFlags*(fo: flagsOpts): seq[string] =
  var defargs = newSeq[string](0)
  # "set(key, val)" sets "key" to "val"
  template set(key: string, val: untyped) =
    var v = astToStr(val)
    when compiles(val.type):
      when val.type is string:
        v = val
      when val.type is int:
        v = $val
    echo "setting: ", key, " <- \"", v, "\""
    if v=="":
      defargs.add "--" & key
    else:
      defargs.add "--" & key & ":" & quoteShell v
  # "key ~ val" sets "key" to "val"
  template `~`(key,val: untyped) =
    set(astToStr(key), val)
  # "key ! val" sets "ccType.key" to "val"
  template `!`(key,val: untyped) =
    set(ccType & "." & astToStr(key), val)

  path ~ "qex/src"

  cc ~ ccType
  # These replace the options of ccType in Nim's config/nim.cfg, which for
  # gcc and clang carry -fno-strict-aliasing: Nim's generated code breaks
  # the aliasing rules.  Nim's nvcc passes the options to its host compiler.
  let na = if ccType in ["gcc", "clang", "nvcc"]: " -fno-strict-aliasing" else: ""
  exe ! cc
  linkerexe ! ld
  options.always ! (cflagsAlways & na)
  options.debug ! cflagsDebug
  options.speed ! cflagsSpeed
  options.linker ! ldflags
  cpp.exe ! cpp
  cpp.linkerexe ! ldpp
  cpp.options.always ! (cppflagsAlways & na)
  cpp.options.debug ! cppflagsDebug
  cpp.options.speed ! cppflagsSpeed
  cpp.options.linker ! ldppflags

  #putenv ~ ("OMPFLAG=" & ompflags)
  if qmpDir != "":
    d ~ ("qmpDir:" & qmpDir)
  if qioDir != "":
    d ~ ("qioDir:" & qioDir)
  if qudaDir != "":
    d ~ ("qudaDir:" & qudaDir)
  if cudaLibDir != "":
    d ~ ("cudaLibDir:" & cudaLibDir)
  if cudaMathLibDir != "":
    d ~ ("cudaMathLibDir:" & cudaMathLibDir)
  if nvhpcDir != "":
    d ~ ("nvhpcDir:" & nvhpcDir)
  if primmeDir != "":
    d ~ ("primmeDir:" & primmeDir)
  if chromaDir != "":
    d ~ ("chromaDir:" & chromaDir)
  if gridDir != "":
    d ~ ("gridDir:" & gridDir)

  if existsenv("FUELCompat") and getenv("FUELCompat")!="0":
    d ~ "FUELCompat"

  threads ~ on
  tlsEmulation ~ off
  verbosity ~ buildVerbosity
  nimcache ~ nimcache
  warning[SmallLshouldNotBeUsed] ~ off
  styleCheck ~ usages
  embedsrc ~ ""
  #exceptions ~ quirky

  if not nimargs.any(proc (x:string):bool = x.startswith("--mm:")):
    mm ~ refc  # FIXME: keep refc default for now

  if not fo.debug:
    d ~ "release"
    d ~ "danger"
    #opt ~ speed
  else:
    echo "debug build"

  # "auto" is resolved from the compiler probe in setNimFlags.
  if simd != "auto":
    for s in simd.split(','):
      case s
      of "QPX":
        d ~ QPX
      of "SSE":
        d ~ SSE
      of "AVX":
        d ~ AVX
      of "AVX512":
        d ~ AVX512
      else: discard

  putenv ~ ("VLEN=" & $vlen)
  for e in envs:
    putenv ~ e
    let t = e.split("=")
    putenv(t[0],join(t[1..^1]))
  # With QEX's loops unrolled in Nim, the kernels that inlineProcs builds for
  # tongpu and hypGpu exceed the default 10^7 iterations of the VM; a value
  # in nimargs comes later and wins.
  if getEnv("STATIC_UNROLL") == "1":
    maxLoopIterationsVM ~ 1000000000
  defargs.add nimargs
  return defargs

#  echo "Finished config file: ", thisDir(), "/config.nims"
