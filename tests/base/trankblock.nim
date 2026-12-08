import testutils
import qex
import layout/qlayout
import sequtils

# The rank index of each cell of the rank grid (qlayout), with and without
# -rankblock, on the layout records of a whole rank grid, whatever the number
# of ranks running.

proc ca(a: openArray[int]): ptr cArray[cint] =
  result = cast[ptr cArray[cint]](alloc(a.len*sizeof(cint)))
  for i, x in a: result[i] = x.cint

proc rankGrid(rg, rb: seq[int]): LayoutQ =
  ## 2 sites per rank and direction
  result.nDim = cint rg.len
  result.physGeom = ca(rg.mapIt(2*it))
  result.rankGeom = ca(rg)
  result.rankBlock = ca(rb)
  result.innerGeom = ca(rg.mapIt(1))
  result.myrank = 1  # quiet
  layoutSetupQ(result)

proc cell(l: var LayoutQ; r: int): seq[int] =
  ## the cell of rank r; layoutCoordQ quits unless the cell maps back to r
  var x = newSeq[cint](l.nDim)
  var li: LayoutIndexQ = (rank: int32 r, index: 0'i32)
  layoutCoordQ(addr l, x, addr li)
  for d in 0..<x.len: result.add int(x[d]) div 2

qexInit()

suite "rank index":
  test "ranks count along t first":
    let rg = @[2,3,2,4]
    var l = rankGrid(rg, @[1,1,1,1])
    for r in 0..<48:
      let c = l.cell(r)
      check r == ((c[0]*rg[1] + c[1])*rg[2] + c[2])*rg[3] + c[3]

  test "rank block 1,1,4,1 in the grid 1,1,4,2":
    var l = rankGrid(@[1,1,4,2], @[1,1,4,1])
    check (0..7).mapIt(l.cell(it)) == @[
      @[0,0,0,0], @[0,0,1,0], @[0,0,2,0], @[0,0,3,0],
      @[0,0,0,1], @[0,0,1,1], @[0,0,2,1], @[0,0,3,1]]

  test "consecutive ranks fill one block after the other":
    for (rg, rb) in [(@[2,3,2,4], @[1,1,2,1]), (@[2,2,4,4], @[1,2,2,2]),
                     (@[1,2,4,6], @[1,1,2,3]), (@[2,3,2,4], @[2,3,2,4])]:
      var l = rankGrid(rg, rb)
      let nb = rb.foldl(a*b)
      var blocks: seq[seq[int]]
      for r in 0..<rg.foldl(a*b):
        let c = l.cell(r)
        var k: seq[int]
        for d in 0..<c.len: k.add c[d] div rb[d]
        if r mod nb == 0:
          check k notin blocks
          blocks.add k
        else:
          check k == blocks[^1]

qexFinalize()
