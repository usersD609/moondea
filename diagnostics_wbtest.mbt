///|
test "preflight finds duplicate observations and measurement conversion preserves factors" {
  let d = Dataset::new(
    ["A", "B", "copy"],
    [[1.0, 3.0], [2.0, 4.0], [1.0, 3.0]],
    [[1.0], [1.0], [1.0]],
  ).unwrap()
  let r = diagnose(d)
  assert_eq(r.duplicate_pairs, [("A", "copy")])
  assert_eq(r.within_solver_range, true)
  near(r.input_spread[0], 2.0)
  near(r.input_spread[1], 4.0 / 3.0)
  let converted = d.rescale([1000.0, 0.001], [100.0]).unwrap()
  for returns in [CRS, VRS, NIRS, NDRS] {
    near(
      input_radial(d, 1, d, returns).unwrap().factor,
      input_radial(converted, 1, converted, returns).unwrap().factor,
    )
  }
  assert_true(d.rescale([0.0, 1.0], [1.0]) is Err(_))
  assert_true(d.rescale([1.0e100, 1.0], [1.0]) is Err(_))
  let wide = Dataset::new(["low", "high"], [[1.0], [1.0e7]], [[1.0], [1.0]]).unwrap()
  assert_true(!diagnose(wide).within_solver_range)
  assert_true(input_crs(wide, 0, wide) is Err(Invalid(_)))
}

///|
test "changing units preserves a degenerate VRS frontier and output rankings" {
  let orig = Dataset::new(
    ["A", "B", "C"],
    [[1.0, 3.0], [3.0, 1.0], [2.0, 2.0]],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  for f in [0.1, 0.125, 0.01, 1.0] {
    let d = orig.rescale([f, 1.0], [1.0]).unwrap()
    let output = evaluate(d, d, VRS, output=true)
    assert_eq(output[2].unwrap().factor, 2.0)
    assert_eq(output[2].unwrap().weights, [0.5, 0.5, 0.0])
    near(output[2].unwrap().projected_inputs[0], 2.0 * f)
    assert_eq(summarize(output, output=true).unwrap().rows[2].rank, 3)
    assert_true(
      !strongly_efficient(d, 2, radial_refined(d, 2, d, VRS).unwrap()).unwrap(),
    )
    near(additive(d, 2, d, VRS).unwrap().normalized_gain, 1.0)
    near(directional(d, 2, d, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 1.0)
    near(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
    let w = rolling_windows([d, d], 2, VRS, output=true).unwrap()
    near(w[1].results[2].unwrap().factor, 2.0)
  }
}

///|
test "solver and preflight agree at the decimal spread boundary" {
  for hi in [13.0, 13.000001] {
    let d = Dataset::new(["A", "B"], [[0.000013], [hi]], [[1.0], [1.0]]).unwrap()
    let report = summarize(evaluate(d, d, CRS, output=true), output=true).unwrap()
    assert_eq(diagnose(d).within_solver_range, hi == 13.0)
    if hi == 13.0 {
      assert_eq(report.failures, 0)
      assert_eq(report.rows[1].rank, 2)
    } else {
      assert_eq(report.failures, 2)
    }
  }
}

///|
test "chained conversions preserve selection without cancelling unmatched units" {
  let d = Dataset::new(["A", "B", "C"], [[1.0, 3.0], [3.0, 1.0], [2.0, 2.0]], [
    [2.0],
    [2.0],
    [1.0],
  ]).unwrap()
  let first = d.rescale([0.1, 1.0], [0.1]).unwrap()
  let second = first.rescale([0.1, 3.0], [0.2]).unwrap()
  let peers = second.select([1, 0]).unwrap()
  let eval = second.select([2]).unwrap()
  let result = output_radial(eval, 0, peers, VRS).unwrap()
  near(result.factor, 2.0)
  near(result.projected_inputs[0], 0.02)
  near(result.projected_outputs[0], 0.04)
  let base = Dataset::new(["A"], [[1.0]], [[1.0]]).unwrap()
  let shown = base.rescale([2.0], [1.0]).unwrap()
  near(input_crs(shown, 0, base).unwrap().factor, 0.5)
  near(input_crs(base, 0, shown).unwrap().factor, 2.0)
}
