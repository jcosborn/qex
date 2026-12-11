import base/metaUtils

echo "* static[T]"
proc fs(x:int, y:static[int]):int = x*y
inlineProcs:
  var x = 2
  let y = x.fs 3
  echo y

echo "* static T, the static argument of a copied proc, a static size"
proc neg(x: float; s: static bool): float =
  if s: -x else: x
proc neg2(x: float; s: static[bool]): float =
  if s: -x else: x
proc last(x: float; k: static int): float =
  var a: array[k, float]
  for i in 0..<k: a[i] = float(i)*x
  a[k-1]
proc outer(x: float; s: static bool): float =
  neg(x, s) + neg2(x, true) + last(x, 3)
inlineProcs:
  let z = outer(2.0, true)
  echo z
  doAssert z == 0.0
