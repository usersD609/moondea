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

///|
test "rescale rounds the full input and output products once at both limits" {
  let d = Dataset::new(["A"], [[381469726.5625]], [[0.1]]).unwrap()
  let step = d.rescale([2.62144e-9], [1.7]).unwrap()
  let converted = step.rescale([1.0e9], [5.88235294117647e-9]).unwrap()
  assert_eq(converted.inputs(), [[1.0e9]])
  assert_eq(converted.outputs(), [[1.0e-9]])
  assert_eq(step.rescale([999999999.0], [1.0]).unwrap().inputs(), [
    [999999999.0],
  ])
  let reverse = Dataset::new(["B"], [[1.3]], [[0.9]])
    .unwrap()
    .rescale([1.0e-5], [1.1])
    .unwrap()
    .rescale([7.692307692307691e-5], [1010101010.10101])
    .unwrap()
  assert_eq(reverse.inputs(), [[1.0e-9]])
  assert_eq(reverse.outputs(), [[1.0e9]])
}

///|
test "chained rescale rejects even one step outside and leaves the source intact" {
  let d = Dataset::new(["A"], [[0.1]], [[0.3]]).unwrap()
  let step = d.rescale([0.1], [0.9]).unwrap()
  assert_true(step.rescale([1.0e11], [1.0]) is Err(Invalid(_)))
  assert_true(step.rescale([1.0], [3.7037037037037036e-9]) is Err(Invalid(_)))
  for invalid in [1.0e300, 1.0e-300, 1L.reinterpret_as_double()] {
    assert_true(step.rescale([invalid], [1.0]) is Err(Invalid(_)))
  }
  assert_eq(step.inputs(), [[0.1 * 0.1]])
  assert_eq(step.outputs(), [[0.3 * 0.9]])
  assert_eq(step.rescale([2.0], [1.0]).unwrap().inputs(), [
    [0.020000000000000004],
  ])
}

///|
test "equivalent exact conversions survive selection and pooled references" {
  let d = Dataset::new(["A"], [[381469726.5625]], [[1.0]]).unwrap()
  let a = d.rescale([2.62144e-9], [1.0]).unwrap().select([0]).unwrap()
  let b = d.rescale([1.31072e-9], [2.0]).unwrap().rescale([2.0], [0.5]).unwrap()
  let pool = pool_periods([a, b], 0, 2).unwrap()
  let peers = pool.rescale([1.0e9], [1.0]).unwrap()
  assert_eq(peers.inputs(), [[1.0e9], [1.0e9]])
  assert_eq(input_crs(peers, 0, peers).unwrap().factor, 1.0)
  assert_true(a.same_conversion(b) && pool.same_conversion(b))
  let approx = d.rescale([0.1], [1.0]).unwrap().rescale([0.1], [1.0]).unwrap()
  let rounded = d.rescale([0.1 * 0.1], [1.0]).unwrap()
  assert_true(!approx.same_conversion(rounded))
}

///|
test "unit conversions round halfway to even, carry and retain long products" {
  let d = Dataset::new(["A"], [[1.0000000000000002, 1.0000000000000007]], [
    [1.0000000000000002],
  ]).unwrap()
  let rounded = d.rescale([1.5, 1.5], [0.9999999999999998]).unwrap()
  assert_eq(rounded.inputs(), [[1.5000000000000004, 1.5000000000000009]])
  assert_eq(rounded.outputs(), [[1.0]])
  let mut chain = Dataset::new(["A"], [[1.0]], [[1.0]]).unwrap()
  for _ in 0..<64 {
    chain = chain
      .rescale([0.1], [10.0])
      .unwrap()
      .rescale([10.0], [0.1])
      .unwrap()
  }
  assert_eq(chain.inputs(), [[1.0000000000000036]])
  assert_eq(chain.outputs(), chain.inputs())
}

///|
test "a changed output conversion cannot disturb common input units" {
  // In original units T=(5,2) is exactly the midpoint. Rounding 3*0.1
  // and 7*0.1 independently would put that midpoint strictly above 0.5.
  let d = Dataset::new(["A", "B", "T"], [[3.0, 3.0], [7.0, 1.0], [5.0, 2.0]], [
    [1.0],
    [1.0],
    [1.0],
  ]).unwrap()
  let t = d.select([2]).unwrap().rescale([0.1, 1.0], [1.0]).unwrap()
  let refs = d.select([0, 1]).unwrap().rescale([0.1, 1.0], [2.0]).unwrap()
  let result = radial_refined(t, 0, refs, VRS, output=true).unwrap()
  assert_eq(result.weights, [0.5, 0.5])
  assert_eq(result.factor, 2.0)
  assert_eq(additive(t, 0, refs, VRS).unwrap().normalized_gain, 1.0)
  assert_eq(
    directional(t, 0, refs, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
    1.0,
  )
  let w = rolling_windows([refs, t], 2, VRS, output=true).unwrap()
  assert_eq(w[1].results[0].unwrap().factor, 2.0)
  let pooled = pool_periods([refs, t], 0, 2).unwrap()
  assert_eq(output_radial(pooled, 2, pooled, VRS).unwrap().factor, 2.0)
  assert_eq(pooled.outputs(), [[2.0], [2.0], [1.0]])
}

///|
test "a different factor in one output leaves other output conversions intact" {
  let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
    [2.0, 3.0],
    [4.0, 0.5],
    [3.0, 2.0],
  ]).unwrap()
  // Both peers and target share the first conversion. In the second
  // column only B is doubled, making the midpoint feasible.
  let a = d.select([0]).unwrap().rescale([1.0], [0.1, 1.0]).unwrap()
  let b = d.select([1]).unwrap().rescale([1.0], [0.1, 2.0]).unwrap()
  let t = d.select([2]).unwrap().rescale([1.0], [0.1, 1.0]).unwrap()
  let p = pool_periods([a, b], 0, 2).unwrap()
  assert_eq(p.outputs()[1][1], 1.0)
  let r = radial_refined(t, 0, p, VRS).unwrap()
  assert_eq(r.factor, 0.5)
  assert_eq(r.weights, [0.5, 0.5])
  assert_eq(additive(t, 0, p, VRS).unwrap().normalized_gain, 0.5)
}
