///|
test "adding a nonbinding efficient peer cannot shrink the output frontier" {
  for u in [0.1, 0.01, 1.0e-6, 1.0e-9] {
    let d = Dataset::new(
      ["A", "B", "C", "D"],
      [[u, 3.0], [3.0 * u, 1.0], [2.0 * u, 2.0], [20.00000000000001 * u, 0.5]],
      [[2.0], [2.0], [1.0], [0.5]],
    ).unwrap()
    for peers in [d.select([0, 1, 2]).unwrap(), d, d.select([3, 1, 0]).unwrap()] {
      for refine in [false, true] {
        let r = evaluate(d, peers, VRS, output=true, refine~)[2].unwrap()
        assert_eq(r.factor, 2.0)
        assert_eq(r.projected_outputs, [2.0])
      }
      near(additive(d, 2, peers, VRS).unwrap().normalized_gain, 1.0)
      near(
        directional(d, 2, peers, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "multiplication evidence must not equate an adjacent reference value" {
  let u = 0.1
  let d = Dataset::new(["a", "b", "c"], [[u], [2.0 * u], [3.0 * u]], [
    [1.0],
    [1.0],
    [1.0],
  ]).unwrap()
  let peer = Dataset::new(["p"], [[0.3]], [[1.0]]).unwrap()
  assert_true(
    output_radial(peer, 0, d.select([2]).unwrap(), VRS) is Err(Infeasible),
  )
  assert_true(output_radial(d, 2, peer, VRS) is Ok(_))
  let above = (0.2.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let almost = Dataset::new(["p"], [[above]], [[1.0]]).unwrap()
  assert_true(output_radial(d, 1, almost, VRS) is Err(Infeasible))
}

///|
test "a non-dominated canonical neighbor must not invalidate a product frontier" {
  let u = 0.1
  let d = Dataset::new(
    ["A", "B", "C"],
    [[u, 3.0], [3.0 * u, 1.0], [2.0 * u, 2.0]],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  let ext = Dataset::new(
    ["A", "B", "C", "D"],
    [[u, 3.0], [3.0 * u, 1.0], [2.0 * u, 2.0], [0.3, 1.5]],
    [[2.0], [2.0], [1.0], [0.5]],
  ).unwrap()
  let selected = d.select([2]).unwrap()
  for reference in [d, ext, ext.select([3, 0, 1]).unwrap()] {
    let primary = output_radial(d, 2, reference, VRS).unwrap()
    assert_eq(primary.factor, 2.0)
    assert_eq(output_radial(selected, 0, reference, VRS).unwrap().factor, 2.0)
    assert_eq(
      radial_refined(d, 2, reference, VRS, output=true).unwrap().factor,
      2.0,
    )
    near(
      directional(d, 2, reference, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    near(additive(d, 2, reference, VRS).unwrap().normalized_gain, 1.0)
  }
  let report = sensitivity(d, 2, ext, VRS, output=true).unwrap()
  assert_eq(report.baseline.factor, 2.0)
  assert_eq(report.exclusions[3].result.unwrap().factor, 2.0)
  let reference = ext.rescale([8.0, 0.25], [2.0]).unwrap()
  let scaled = d.rescale([8.0, 0.25], [2.0]).unwrap()
  assert_eq(output_radial(scaled, 2, reference, VRS).unwrap().factor, 2.0)
  let pooled = pool_periods([scaled], 0, 1).unwrap()
  assert_eq(output_radial(pooled, 2, reference, VRS).unwrap().factor, 2.0)
}

///|
test "extending a production set cannot erase a dual input contraction" {
  let f = 0.1
  let z = [[f, 3.0], [3.0 * f, 1.0], [2.0 * f, 2.0]]
  let d = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [2.0]], z).unwrap()
  let r = Dataset::new(["A", "B", "C", "D"], [[1.0], [1.0], [2.0], [3.0]], [
    z[0],
    z[1],
    z[2],
    [0.3, 1.0],
  ]).unwrap()
  for peers in [d, r] {
    near(radial_refined(d, 2, peers, VRS).unwrap().factor, 0.5)
  }
}
