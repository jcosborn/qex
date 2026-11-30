import base/metaUtils
import physics/qcdTypes, maths/matrixFunctions

# Types of the declarations in a copied proc.  A typed body keeps the type
# of a declaration as written: `var u: type(r)` holds r as an identifier,
# which in the copy names nothing, a variable of the caller, or for a var
# parameter r the address that the copy binds r to.

template twice(r, x: typed) =
  let tr = 2.0*x
  var c: type(tr)  # tr of the template's own symbols
  c = tr
  r = c

proc local(r: var float; x: float) =
  let s = x + 1.0
  var u: type(s)
  u = s
  twice(r, u)

proc param(r: var float; x: float) =
  var u: type(x)
  u = 3.0*x
  r = u + typeof(x)(1) + default(type(x))

proc varParam(r: var float; x: float) =
  var u: type(r)
  u = 4.0*x
  r = u + typeof(r)(1)

proc run =
  let x = 1.0 + 1.0/1073741824.0  # 1 + 2^-30: 1 in float32, exact sums below
  var r {.used.} = 0'f32          # a variable of the caller named r
  var y = 0.0
  inlineProcs:
    local(y, x)
  echo "* type(x) of a local: ", y
  doAssert y == 2.0*(x + 1.0)
  inlineProcs:
    param(y, x)
  echo "* type(x) of a parameter: ", y
  doAssert y == 3.0*x + 1.0
  inlineProcs:
    varParam(y, x)
  echo "* type(x) of a var parameter: ", y
  doAssert y == 4.0*x + 1.0

  # QEX's projections: rsqrtPHM3 declares `var c0,c1,c2: type(tr)` of a
  # local, rsqrtPHM3f `type(tr)` of a parameter, and projectUderiv(r, x, c)
  # `var u: type(r)` of a var parameter.
  var a, c, u, d, e, v, f, g: DColorMatrix
  for i in 0..2:
    for j in 0..2:
      a[i,j] := newComplex(1.0/float(1+i+2*j), 0.1*float(i-j))
      c[i,j] := newComplex(0.3*float(i*j), 1.0/float(2+i+j))
  inlineProcs:
    u.projectU a
    d.projectUderiv(u, a, c)
    e.projectUderiv(a, c)
  v.projectU a
  f.projectUderiv(v, a, c)
  g.projectUderiv(a, c)
  let du = norm2(u - v)/norm2(v)
  let dd = norm2(d - f)/norm2(f)
  let de = norm2(e - g)/norm2(g)
  echo "* projectU, projectUderiv(r, u, x, c), projectUderiv(r, x, c): ", [du, dd, de]
  echo "  |.|^2 of the copies: ", [u.norm2, d.norm2, e.norm2], " of the calls: ", [v.norm2, f.norm2, g.norm2]
  doAssert du < 1e-20 and dd < 1e-20 and de < 1e-20

run()
