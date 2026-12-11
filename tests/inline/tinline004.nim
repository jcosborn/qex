import base/metaUtils

echo "* redeclaration of formal params"
proc redecl(x:var float, y:float) =
  block:
    var x = x
    x += y
    var y = y
    y += 1
    #echo x," ",y
  x += 3
  let x = x
  var y = y
  y += x
  #echo x," ",y
block:
  echo "Without inlining:"
  var x = 1.0
  var y = 0.1
  x.redecl(y+0.01)
  echo x," ",y
block:
  echo "With inlining:"
  inlineProcs:
    var x = 1.0
    var y = 0.1
    x.redecl(y+0.01)
  echo x," ",y

echo "* typeof of a local that redeclares a formal param"
proc redecl2(r: var float, x: float) =
  var x = 2.0*x
  r = x + typeof(x)(1)
block:
  var r = 0.0
  inlineProcs:
    r.redecl2(1.0)
  echo r
  doAssert r == 3.0

echo "* a local with pragmas or a loop variable that redeclares a formal param"
proc redecl3(r: var float, x: float) =
  let y = 2.0*x
  var x {.noInit.}: float
  x = 5.0
  r = x + y
block:
  var r = 0.0
  inlineProcs:
    r.redecl3(1.0)
  echo r
  doAssert r == 7.0
proc redecl4(r: var float, i: int) =
  for i in 0..<3: r += float(i)
  r += float(i)
block:
  var r = 0.0
  inlineProcs:
    r.redecl4(10)
  echo r
  doAssert r == 13.0
