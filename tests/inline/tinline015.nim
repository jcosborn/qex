import base/[metaUtils, basicOps]
import macros
getOptimPragmas()

# inlineProcs copies the body of a proc into the code, except for procs
# marked for kernels (gpuInline, gpuCall) and system procs that call other
# procs or that a copy gets wrong, which stay calls; it stops on a proc
# whose copy would go wrong.

proc twice(x: float): float {.gpuInline.} = 2.0*x
proc thrice(x: float): float {.gpuCall.} = 3.0*x
proc plus1(x: float): float = x + 1.0
proc at(x: var array[3, float]; i: int): var float = x[i]
proc cadd(x, y: cint): cint =
  {.emit: "result = x + y;".}
proc swap2(r: var float; x, y: float) =
  var a = x
  var b = y
  (a, b) = (b, a)  # Nim declares a temporary for the tuple
  r += a - b

macro calls(name: static string; body: typed): untyped =
  ## the calls of name in body, with body
  # count takes the name as an argument: Nim 2.2 reads a static parameter
  # that a nested proc captures as empty
  proc count(x: NimNode; s: string): int =
    if x.kind == nnkTypeOfExpr: return
    if x.kind in CallNodes and x[0].kind == nnkSym and $x[0] == s: inc result
    for c in x: result += count(c, s)
  when defined(dumpCalls): echo body.treeRepr
  result = newStmtList(body, newLit(count(body, name)))

macro redeclared(body: typed): untyped =
  ## the symbols that two let or var sections of body declare, with body
  proc count(x: NimNode; seen: var seq[NimNode]): int =
    if x.kind in {nnkLetSection, nnkVarSection}:
      for d in x:
        for i in 0..<d.len-2:
          let s = if d[i].kind == nnkPragmaExpr: d[i][0] else: d[i]
          if s in seen: inc result else: seen.add s
    for c in x: result += count(c, seen)
  var seen: seq[NimNode]
  result = newStmtList(body, newLit(count(body, seen)))

proc run =
  var r = 0.0
  let kept = calls("twice"):
    inlineProcs:
      r = thrice(twice(plus1(1.0)))
  echo "* marked procs stay calls: ", r, " ", kept
  doAssert r == 12.0 and kept == 1
  let copied = calls("plus1"):
    inlineProcs:
      r = plus1(r)
  echo "* other procs are copied: ", r, " ", copied
  doAssert r == 13.0 and copied == 0
  let redecl = redeclared:
    inlineProcs:
      swap2(r, 1.0, 3.0)
      swap2(r, 1.0, 3.0)
  echo "* each copy declares its own variables: ", r, " ", redecl
  doAssert r == 17.0 and redecl == 0
  let mins = calls("min"):
    inlineProcs:
      r = min(r, 2.0) + max(r, 3.0)
  let abss = calls("abs"):
    inlineProcs:
      r = abs(-r)
  echo "* system procs of magics and C functions are copied: ", r, " ", mins, " ", abss
  doAssert r == 19.0 and mins == 0 and abss == 0
  var a = [1.0, 2.0, 3.0]
  inlineProcs:
    r = a[^1]  # [] of system for a var array returns a var
  echo "* system procs that a copy gets wrong stay calls: ", r
  doAssert r == 3.0
  doAssert not compiles((inlineProcs: (at(a, 1) = 5.0)))
  doAssert not compiles((inlineProcs: (discard cadd(1, 2))))
  echo "* a var result and C text naming a parameter stop the compile"

run()
