import testutils
import qex
import backend/cgfield

# A program that imports backend/cgfield without backend/accel.  The
# reductions of field views are generic procs whose kernels capture a
# GpuSum, and Nim looks up its toGpu where the program instantiates them.

qexInit()

proc sums(lo: Layout): array[3, float] =
  ## |x|^2, Re (x, x) and the largest |x(e)|^2 of a field view of ones
  var a = lo.ColorVector()
  a := 1
  let x = toGpu(a)
  let m = siteRed(x, e, [roMax], [simdMax(norm2(x[e]))])
  [x.norm2, redot(x, x), m[0]]

let lo = latticeFromLocalLattice([4,4,4,8], nRanks).newLayout

suite "backend/cgfield without backend/accel":
  test "norm2, redot and siteRed of a field view":
    let v = 3.0*float(lo.physVol)
    check sums(lo) == [v, v, 3.0]

  test "norm2 of a view of real sites":
    when backendIsCpu:  # a device has no view of a real field
      var a = lo.Real()
      a := 2
      check toGpu(a).norm2 == 4.0*float(lo.physVol)

qexFinalize()
