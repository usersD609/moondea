///|
test "dataset snapshots and row selection" {
  let x = [[2.0], [4.0]]
  let d = Dataset::new(["A", "B"], x, [[1.0], [1.0]]).unwrap()
  x[0][0] = 99.0
  assert_eq(d.inputs()[0][0], 2.0)
  let out = d.inputs()
  out[0][0] = 88.0
  assert_eq(d.inputs()[0][0], 2.0)
  assert_eq(d.select([1]).unwrap().names(), ["B"])
  assert_true(d.select([0, 0]) is Err(_))
}

///|
test "empty or Unicode whitespace-only names are invalid without trimming actual labels" {
  for space in ["", "\u00A0", "\u2003", "\u3000", " \t\u202F\n"] {
    assert_true(Dataset::new([space], [[1.0]], [[1.0]]) is Err(Invalid(_)))
    let d = Dataset::new([space + "A" + space], [[1.0]], [[1.0]]).unwrap()
    assert_eq(d.names(), [space + "A" + space])
    assert_true(PanelTable::new(d, [space], ["y"]) is Err(Invalid(_)))
    assert_true(PanelTable::new(d, ["x"], [space]) is Err(Invalid(_)))
  }
}

///|
test "dataset refuses malformed values and dimensions" {
  assert_true(Dataset::new([" \t "], [[1.0]], [[1.0]]) is Err(Invalid(_)))
  assert_true(read_csv("unit,input:x,output:y\n\"  \",1,1") is Err(Invalid(_)))
  let padded = read_csv("unit,input:x,output:y\n\" A \",1,1").unwrap()
  assert_eq(padded.dataset().names(), [" A "])
  let blank = padded.to_json().stringify().replace_all(old=" A ", new="   ")
  assert_true(read_json(blank) is Err(Invalid(_)))
  assert_true(Dataset::new([], [], []) is Err(_))
  assert_true(Dataset::new(["A"], [[0.0]], [[1.0]]) is Err(_))
  assert_true(
    Dataset::new(["A", "A"], [[1.0], [2.0]], [[1.0], [1.0]]) is Err(_),
  )
  assert_true(
    Dataset::new(["A", "B"], [[1.0], [2.0, 3.0]], [[1.0], [1.0]]) is Err(_),
  )
  assert_true(Dataset::new(["A"], [[1.0 / 0.0]], [[1.0]]) is Err(_))
}

///|
test "select rejects nonadjacent duplicates and checks every index first" {
  let data = Dataset::new(["A", "B", "C"], [[1.0], [2.0], [3.0]], [
    [1.0],
    [2.0],
    [3.0],
  ]).unwrap()
  assert_true(data.select([2, 0, 2]) is Err(Invalid("duplicate unit name")))
  for indices in [[0, 0, 3], [2, -1]] {
    assert_true(
      data.select(indices) is Err(Invalid("row index outside dataset")),
    )
  }
  assert_true(data.select([]) is Err(Invalid(_)))
  assert_true(data.select([0, 1, 2, 0]) is Err(Invalid(_)))
}

///|
test "selection and unit conversion keep refinement proofs local to each panel" {
  let d = Dataset::new(["A", "B"], [[1.0], [2.0]], [[1.0], [1.0]]).unwrap()
  let proof = radial_refined(d, 0, d, CRS).unwrap()
  assert_true(strongly_efficient(d, 0, proof).unwrap())
  for other in [d.select([0, 1]).unwrap(), d.rescale([1.0], [1.0]).unwrap()] {
    assert_true(strongly_efficient(other, 0, proof) is Err(Invalid(_)))
    let own = radial_refined(other, 0, other, CRS).unwrap()
    assert_true(strongly_efficient(other, 0, own).unwrap())
  }
}

///|
test "nested selections retain the full measurement history but only selected peers" {
  let d = Dataset::new(
    ["A", "B", "T", "D"],
    [[1.0, 3.0], [3.0, 1.0], [2.0, 2.0], [4.0, 4.0]],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  let order = [3, 1, 0]
  let partial = d.select(order).unwrap()
  order[0] = 2
  let peers = partial
    .rescale([0.1, 1.0], [2.0])
    .unwrap()
    .select([1, 2])
    .unwrap()
  let target = d.select([2]).unwrap().rescale([0.1, 1.0], [1.0]).unwrap()
  let inputs = peers.inputs()
  inputs[0][0] = 77.0
  let labels = peers.names()
  labels[1] = "modified"
  assert_eq(partial.names(), ["D", "B", "A"])
  assert_eq(peers.names(), ["B", "A"])
  assert_eq(peers.inputs(), [[3.0 * 0.1, 1.0], [0.1, 3.0]])
  assert_eq(peers.visible_grid.x[0].readings, [0.1, 3.0 * 0.1, 0.2, 0.4])
  let result = output_radial(target, 0, peers, VRS).unwrap()
  assert_eq(result.reference_names, ["B", "A"])
  assert_eq(result.weights, [0.5, 0.5])
  assert_eq(result.factor, 4.0)
  assert_eq(result.projected_outputs, [4.0])
}
