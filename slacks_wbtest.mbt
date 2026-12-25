///|
test "column scaling preserves the shared radial face of collinear observations" {
  let data = Dataset::new(
    ["A", "B", "C", "E"],
    [[1.0, 2.0], [11.0, 11.0], [8.0, 7.0], [12.0, 12.0]],
    [[4.0, 9.0], [7.0, 3.0], [10.0, 13.0], [16.0, 6.0]],
  ).unwrap()
  for returns in [VRS, NIRS] {
    let result = radial_refined(data, 1, data, returns).unwrap()
    near(result.factor, 4.5 / 11.0)
    near(result.projected_outputs[1], 11.0)
    near(result.output_slacks[1], 8.0)
    let converted = data.rescale([3.0, 0.25], [5.0, 7.0]).unwrap()
    let other = radial_refined(converted, 1, converted, returns).unwrap()
    near(other.output_slacks[1], 56.0)
  }
}

///|
test "VRS refinement stays on the input face even for a steep frontier" {
  for gap in [1.0e-8, 5.0e-13] {
    let data = Dataset::new(["A", "B"], [[1.0], [1.0 + gap]], [[1.0], [2.0]]).unwrap()
    let refined = radial_refined(data, 0, data, VRS).unwrap()
    assert_eq(refined.factor, 1.0)
    assert_eq(refined.weights[1], 0.0)
    assert_eq(refined.output_slacks[0], 0.0)
    assert_true(strongly_efficient(data, 0, refined).unwrap())
  }
}

///|
test "VRS output refinement cannot buy input slack with output shortfall" {
  let data = Dataset::new(["B", "A"], [[0.5], [1.0]], [[1.0 - 5.0e-13], [1.0]]).unwrap()
  let refined = evaluate(data, data, VRS, output=true)[1].unwrap()
  assert_eq(refined.factor, 1.0)
  assert_eq(refined.weights[0], 0.0)
  assert_eq(refined.input_slacks[0], 0.0)
  assert_true(strongly_efficient(data, 1, refined).unwrap())
}

///|
test "second stage distinguishes weak from strong radial efficiency" {
  let d = Dataset::new(["weak", "peer"], [[1.0, 2.0], [1.0, 1.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  let r = radial_refined(d, 0, d, VRS).unwrap()
  near(r.factor, 1.0)
  near(r.input_slacks[1], 1.0)
  assert_true(!strongly_efficient(d, 0, r).unwrap())
  assert_true(
    strongly_efficient(d, 1, radial_refined(d, 1, d, VRS).unwrap()).unwrap(),
  )
  assert_true(strongly_efficient(d, 0, r, tolerance=0.0) is Err(_))
  let o = radial_refined(d, 0, d, VRS, output=true).unwrap()
  near(o.factor, 1.0)
  near(o.input_slacks[1], 1.0)
}

///|
test "nonfinite mutable result slacks cannot certify strong efficiency" {
  let d = Dataset::new(["A", "B"], [[1.0], [2.0]], [[1.0], [1.0]]).unwrap()
  for bad in [0.0 / 0.0, 1.0 / 0.0, -1.0 / 0.0] {
    for unit in [0, 1] {
      let r = radial_refined(d, unit, d, CRS).unwrap()
      r.input_slacks[0] = bad
      assert_true(strongly_efficient(d, unit, r) is Err(Invalid(_)))
      let r = radial_refined(d, unit, d, CRS).unwrap()
      r.output_slacks[0] = bad
      assert_true(strongly_efficient(d, unit, r) is Err(Invalid(_)))
    }
  }
  let r = radial_refined(d, 0, d, CRS).unwrap()
  assert_true(
    strongly_efficient(d, 0, { ..r, factor: 0.0 / 0.0, }) is Err(Invalid(_)),
  )
  assert_true(strongly_efficient(d, 0, r).unwrap())
}

///|
test "strong efficiency rejects raw, foreign and mutated refinement evidence" {
  let d = Dataset::new(["weak", "peer"], [[1.0, 2.0], [1.0, 1.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  let other = Dataset::new(["weak", "peer"], [[1.0, 2.0], [2.0, 2.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  let raw = input_radial(d, 0, d, VRS).unwrap()
  assert_true(strongly_efficient(d, 0, raw) is Err(Invalid(_)))
  let stale = radial_refined(other, 0, other, VRS).unwrap()
  assert_true(strongly_efficient(d, 0, stale) is Err(Invalid(_)))
  let r = radial_refined(d, 0, d, VRS).unwrap()
  assert_eq(strongly_efficient(d, 0, r).unwrap(), false)
  r.input_slacks[1] = 0.0
  assert_true(strongly_efficient(d, 0, r) is Err(Invalid(_)))
}
