## The two forms of an operation timed in turn, and check lines, for begauge
## and behyp: the array kernels (a) and the library (b) of each row.
##
## A device holds its power: after an idle phase a PVC tile draws 270 W for
## 0.3 s, then 215 W at a lower clock, and a row timed right after host work
## ran 14 to 17% faster than in a sustained run.  pair therefore runs a and b
## in turn for at least `warm` seconds, then times `reps` calls of a, of b,
## of a and of b without host work in between (pass 1, pass 2), and prints
## the best and the mean of each block of calls.  The ratios b/a of all rows
## follow at the end, from `finish`.
import qex
import std/[monotimes, times, math, strformat, strutils]

type Turns* = object
  reps*: int  # timed calls of a form in a pass
  warm*: float  # seconds of the two forms in turn before pass 1
  ratios: seq[tuple[row: string, r: array[4, float]]]  # b/a: best and mean of pass 1, of pass 2
  pass*, fail*: int  # check lines that passed and failed

proc secs(t0, t1: MonoTime): float = 1e-9*float(inNanoseconds(t1 - t0))
proc mean(t: seq[float]): float = sum(t)/float(t.len)

proc report(tu: var Turns; row: string; nw: int; ta, tb: array[2, seq[float]]) =
  var r: array[4, float]
  for (f, t) in [("array", ta), ("library", tb)]:
    var s = &"time  {row:<16} {f:<8} {nw:7d}"
    for p in 0..1: s &= &"   {1e3*min(t[p]):10.4f} {1e3*mean(t[p]):10.4f}"
    echo s
  for p in 0..1:
    r[2*p] = min(tb[p])/min(ta[p])
    r[2*p+1] = mean(tb[p])/mean(ta[p])
  tu.ratios.add (row, r)

proc timeHeader*(tu: Turns) =
  echo &"time [ms per call]: untimed calls of each form, then the best and the mean of {tu.reps} calls in pass 1 and in pass 2"
  echo &"time  {\"row\":<16} {\"form\":<8} {\"untimed\":>7}   {\"best 1\":>10} {\"mean 1\":>10}   {\"best 2\":>10} {\"mean 2\":>10}"

template pair*(tu: var Turns; row: string; a, b: untyped) =
  ## times the forms a and b of a row in turn, a before b; a and b are calls
  ## with the same number of collective operations on every rank
  block:
    var ta, tb: array[2, seq[float]]
    for p in 0..1:
      ta[p] = newSeq[float](tu.reps)
      tb[p] = newSeq[float](tu.reps)
    a
    b
    let t0 = getMonoTime()
    a
    b
    var c = tu.warm/secs(t0, getMonoTime())  # pairs of calls in warm seconds; equal on all ranks
    rankMax(c)
    let nw = int(ceil(c))
    for i in 0..<nw:
      a
      b
    for p in 0..1:
      commsBarrier()  # every block starts on all ranks together
      for r in 0..<tu.reps:
        let s = getMonoTime()
        a
        ta[p][r] = secs(s, getMonoTime())
      commsBarrier()
      for r in 0..<tu.reps:
        let s = getMonoTime()
        b
        tb[p][r] = secs(s, getMonoTime())
    tu.report(row, nw + 2, ta, tb)

proc check*(tu: var Turns; what: string; v, tol: float) =
  ## a check line, PASS for v <= tol
  let ok = v <= tol
  if ok: inc tu.pass else: inc tu.fail
  echo &"check  {what:<52} {v:10.3e}  {(if ok: \"PASS\" else: \"FAIL\")} (<= {tol})"

proc rel*(a, b: float): float = abs(a - b)/abs(b)

proc rel2*(a, b: seq[Field]): float =
  ## |a-b|^2/|b|^2 summed over the fields and the ranks
  var d, s = 0.0
  threads:
    var dt, st = 0.0
    for mu in 0..<a.len:
      dt += norm2(a[mu] - b[mu])
      st += b[mu].norm2
    threadMaster:
      d = dt
      s = st
  d/s

proc rel2*(a, b: seq[float]): float =
  ## |a-b|^2/|b|^2 of the reals of all ranks
  var d, s = 0.0
  for i in 0..<a.len:
    d += (a[i] - b[i])^2
    s += b[i]^2
  rankSum(d, s)
  d/s

proc memory*(part: string; obj, arr: int) =
  ## the device memory of a part: obj bytes of objects of the array kernels,
  ## about as much of the library's, and arr bytes of arrays of the program
  template gb(b: int): string = formatFloat(1e-9*float(b), ffDecimal, 3)
  echo &"part {part}: device memory of a rank [GB]: objects of the array kernels {gb(obj)}, of the library about as much, arrays of the program {gb(arr)}, in all about {gb(2*obj + arr)}"

proc finish*(tu: Turns) =
  ## the ratios of all rows and the count of the checks
  echo "ratio library/array [time over time] of the best and of the mean in pass 1 and in pass 2"
  echo &"ratio  {\"row\":<16}   {\"best 1\":>10} {\"mean 1\":>10}   {\"best 2\":>10} {\"mean 2\":>10}"
  for (row, r) in tu.ratios:
    echo &"ratio  {row:<16}   {r[0]:10.4f} {r[1]:10.4f}   {r[2]:10.4f} {r[3]:10.4f}"
  echo &"checks: {tu.pass} PASS, {tu.fail} FAIL"
