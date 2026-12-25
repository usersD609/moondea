///|
test "normalized additive gain identifies joint improvements" {
  let d = Dataset::new(["poor", "good"], [[2.0], [1.0]], [[1.0], [2.0]]).unwrap()
  let r = additive(d, 0, d, VRS).unwrap()
  near(r.normalized_gain, 1.5)
  near(r.target.projected_inputs[0], 1.0)
  near(r.target.projected_outputs[0], 2.0)
  near(additive(d, 1, d, VRS).unwrap().normalized_gain, 0.0)
  assert_true(additive(d, 1, d, VRS, budget=0) is Err(IterationLimit))
}

///|
test "additive improvement preserves strict dominance under peer permutations" {
  let h = Array::make(5, 1000000.0)
  let d = Dataset::new(
    ["A", "B", "C"],
    [[2000.0, 1003.0], [2000.0, 1002.0], [1.0e9, 1.0e9]],
    [h, h, Array::make(5, 1.0)],
  ).unwrap()
  for peers in [d, d.select([1, 0, 2]).unwrap()] {
    let r = additive(d, 2, peers, CRS).unwrap()
    assert_eq(r.target.projected_inputs, [1.0e9, 501000000.0])
    assert_eq(r.target.projected_outputs, Array::make(5, 5.0e11))
    let t = PanelTable::new(peers, ["x", "z"], ["a", "b", "c", "d", "e"]).unwrap()
    let q = Json::object({
      "schema": Json(1),
      "operation": Json("additive"),
      "unit": Json(2),
      "data": t.to_json(),
    })
    let result = execute_request(q.stringify()).unwrap()
    guard result is Object(obj) else { fail("missing result") }
    guard obj["target"] is Object(target) else { fail("missing target") }
    assert_eq(target["projected_inputs"], Json([1.0e9, 501000000.0]))
  }
}

///|
test "one-output additive model retains a small binary-exact improvement" {
  let d = Dataset::new(
    ["A", "B", "C"],
    [[2.0, 1.000030517578125], [2.0, 1.0], [524288.0, 524288.0]],
    [[600000.0], [600000.0], [1.0]],
  ).unwrap()
  for peers in [d, d.select([1, 0, 2]).unwrap()] {
    let r = additive(d, 2, peers, CRS).unwrap()
    assert_eq(r.target.projected_inputs, [524288.0, 262144.0])
    assert_eq(r.target.projected_outputs, [157286400000.0])
  }
}

///|
test "additive gain keeps exact zero and does not cancel a real small slack" {
  let row = Dataset::new(["T"], [[0.1]], [[1.0]]).unwrap()
  for x in [3.0, 5.0, 7.0, 11.0, 13.0, 17.0, 19.0] {
    let peer = Dataset::new(["P"], [[x]], [[10.0 * x]]).unwrap()
    assert_eq(additive(row, 0, peer, CRS).unwrap().normalized_gain, 0.0)
  }
  let one = Dataset::new(["P"], [[1.0]], [[1.0]]).unwrap()
  let next = Dataset::new(["T"], [[1.0000000000000002]], [[1.0]]).unwrap()
  let more = Dataset::new(["Q"], [[1.0]], [[1.0000000000000002]]).unwrap()
  assert_eq(
    additive(next, 0, one, VRS).unwrap().normalized_gain,
    1.0 / 5000000000000001.0,
  )
  assert_eq(additive(one, 0, more, VRS).unwrap().normalized_gain, 2.0e-16)
}
