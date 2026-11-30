import qex
import testutils

# The adjoint of a lane view.  The adjoint of a complex number is a proc; with
# lane views as parts it once returned a wrapper that pointed to one of its
# own locals.

qexInit()
let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout

suite "lane views":
  test "the adjoint of a matrix lane times a vector lane":
    var rng = lo.newRNGField(RngMilc6, 4321)
    var m = lo.ColorMatrix()
    var a = lo.ColorVector()
    var r = lo.ColorVector()
    var s = lo.ColorVector()
    m.gaussian rng
    a.gaussian rng
    for i in lo.sites:
      r{i} := m{i}.adj * a{i}
    threads:
      s := m.adj * a
    var d, n: float
    threads:
      let x = norm2(r - s)
      let y = s.norm2
      threadSingle:
        d = x
        n = y
    echo "|r - s|^2/|s|^2: ", d/n
    check d <= 1e-28*n

qexFinalize()
