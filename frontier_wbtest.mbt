///|
test "dominated precision outlier cannot remove a VRS output projection" {
  for last in [2.0, 2.000000000000001, 2.0000000000000004, 99999.99999999999] {
    let d = Dataset::new(
      ["A", "B", "C", "D"],
      [[0.1, 3.0], [0.5, 1.0], [0.3, 2.0], [last, 4.0]],
      [[2.0], [2.0], [1.0], [0.5]],
    ).unwrap()
    for refine in [true, false] {
      let batch = evaluate(d, d, VRS, output=true, refine~)
      let result = batch[2].unwrap()
      // Both inputs bind at A/2+B/2; no convex combination can exceed 2.
      assert_eq(result.factor, 2.0)
      assert_eq(result.projected_outputs, [2.0])
      assert_eq(result.weights, [0.5, 0.5, 0.0, 0.0])
      let row = summarize(batch, output=true).unwrap().rows[2]
      assert_eq(row.score, 0.5)
      assert_eq(row.rank, 3)
      if refine {
        assert_false(strongly_efficient(d, 2, result).unwrap())
      }
    }
    let peers = d.select([3, 1, 0]).unwrap()
    assert_eq(output_radial(d, 2, peers, VRS).unwrap().weights, [0.0, 0.5, 0.5])
    assert_eq(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
    let check = sensitivity(d, 2, d, VRS, output=true).unwrap()
    assert_eq(check.baseline.factor, check.exclusions[3].result.unwrap().factor)
    near(additive(d, 2, peers, VRS).unwrap().normalized_gain, 1.0)
    near(
      directional(d, 2, peers, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
}

///|
test "input projection and scale efficiency survive a long decimal in another row" {
  let d = read_csv(
      "unit,input:x,output:y,output:z\nA,1,0.1,3\nB,1,0.3,1\nC,2,0.2,2\nD,3,0.0900000000000001,0.5",
    )
    .unwrap()
    .dataset()
  let peers = d.select([0, 1, 3]).unwrap()
  let r = radial_refined(d, 2, peers, VRS).unwrap()
  assert_eq(r.factor, 0.5)
  assert_eq(r.weights, [0.5, 0.5, 0.0])
  assert_eq(r.projected_inputs, [1.0])
  assert_eq(scale_efficiency(d, 2).unwrap().scale_efficiency, 1.0)
  near(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.5)
  near(directional(d, 2, d, VRS, [1.0], [0.0, 0.0]).unwrap().distance, 0.5)
}

///|
test "a non-dominated outlier cannot force the midpoint off a decimal frontier" {
  // D has a unique tiny second input but is prohibitively expensive on x.
  for u in [1.0e-9, 0.1, 1000.0] {
    let x = if u == 0.1 { 0.3 } else if u == 1.0e-9 { 3.0e-9 } else { 3000.0 }
    let d = Dataset::new(
      ["A", "B", "C", "D"],
      [[u, 3.0], [5.0 * u, 1.0], [x, 2.0], [22.123456789012345 * u, 0.5]],
      [[2.0], [2.0], [1.0], [0.5]],
    ).unwrap()
    assert_eq(output_radial(d, 2, d, VRS).unwrap().factor, 2.0)
    let below = (x.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let row = Dataset::new(["below"], [[below, 2.0]], [[1.0]]).unwrap()
    assert_true(
      output_radial(row, 0, d.select([0, 1, 3]).unwrap(), VRS)
      is Err(Infeasible),
    )
  }
}

///|
test "a dominated off-grid row preserves measurements produced by a common multiplier" {
  let f = 0.1
  let d = Dataset::new(
    ["A", "B", "C", "D"],
    [[f, 3.0], [3.0 * f, 1.0], [2.0 * f, 2.0], [8.123456789012345, 4.0]],
    [[2.0], [2.0], [1.0], [0.5]],
  ).unwrap()
  assert_eq(output_radial(d, 2, d, VRS).unwrap().factor, 2.0)
}

///|
test "off-grid tradeoffs do not invalidate a common multiplication unit" {
  for f in [0.1, 1.0e-4, 1.0e-9] {
    let d = Dataset::new(
      ["A", "B", "C", "D"],
      [[f, 3.0], [3.0 * f, 1.0], [2.0 * f, 2.0], [21.112345678901234 * f, 0.5]],
      [[2.0], [2.0], [1.0], [0.5]],
    ).unwrap()
    let ext = d.select([0, 1, 3]).unwrap()
    let r = output_radial(d, 2, ext, VRS).unwrap()
    assert_eq(r.factor, 2.0)
    assert_eq(r.weights, [0.5, 0.5, 0.0])
  }
}

///|
test "a one-ULP perturbation must not invent a multiplication grid" {
  let peers = Dataset::new(["A", "B"], [[57.187, 5.0], [285.935, 1.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let row = Dataset::new(
    ["mid", "below"],
    [[171.561, 3.0], [171.56099999999998, 3.0]],
    [[1.0], [1.0]],
  ).unwrap()
  assert_eq(output_radial(row, 0, peers, VRS).unwrap().factor, 2.0)
  assert_true(output_radial(row, 1, peers, VRS) is Err(Infeasible))
  let dual = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [18.852, 7.0],
    [131.964, 1.0],
  ]).unwrap()
  let test_row = Dataset::new(["above"], [[2.0]], [[56.556000000000004, 5.0]]).unwrap()
  assert_true(radial_refined(test_row, 0, dual, VRS) is Err(Infeasible))
}

///|
test "adjacent observations remain distinct even with a unit anchor" {
  let peers = Dataset::new(
    ["A", "B", "D"],
    [[0.1, 3.0], [0.2, 2.0], [0.30000000000000004, 1.0]],
    [[2.0], [2.0], [2.0]],
  ).unwrap()
  let row = Dataset::new(["C"], [[0.3, 1.0]], [[1.0]]).unwrap()
  assert_true(output_radial(row, 0, peers, VRS) is Err(Infeasible))
}

///|
test "CSV permits quoted CR but rejects standalone CR record separators" {
  let t = read_csv("unit,input:x,output:y\n\"a\rb\",1,2").unwrap()
  assert_eq(t.dataset().names(), ["a\rb"])
  assert_true(read_csv("unit,input:x,output:y\ra,1,2") is Err(Invalid(_)))
}

///|
test "a dominated peer spelling an active product differently cannot block the frontier" {
  for f in [0.1, 1.0e-4, 1.0e-9] {
    let decimal_peer = if f == 0.1 {
      0.3
    } else if f == 1.0e-4 {
      0.0003
    } else {
      3.0e-9
    }
    let d = Dataset::new(
      ["D", "A", "C", "B"],
      [[decimal_peer, 4.0], [f, 3.0], [2.0 * f, 2.0], [3.0 * f, 1.0]],
      [[0.5], [2.0], [1.0], [2.0]],
    ).unwrap()
    let r = output_radial(d, 2, d, VRS).unwrap()
    assert_eq(r.factor, 2.0)
    assert_eq(r.weights, [0.0, 0.5, 0.0, 0.5])
    assert_eq(r.reference_names, d.names())
    assert_eq(additive(d, 2, d, VRS).unwrap().target.weights, r.weights)
    let direction = directional(d, 2, d, VRS, [0.0, 0.0], [1.0]).unwrap()
    assert_eq(direction.weights, r.weights)
    assert_eq(direction.projected_outputs, [2.0])
  }
}

///|
test "products from two different units cannot erase a strict input gap" {
  let smaller = 30.0 * 1.0e-6
  let larger = 3.0 * 1.0e-5
  assert_true(smaller < 3.0e-5 && larger > 3.0e-5)
  let peers = Dataset::new(
    ["A", "B", "C", "D", "E"],
    [[1.0e-6, 5.0], [2.0e-6, 4.0], [1.0e-5, 3.0], [2.0e-5, 2.0], [larger, 1.0]],
    [[2.0], [2.0], [2.0], [2.0], [2.0]],
  ).unwrap()
  let target = Dataset::new(["T"], [[smaller, 1.0]], [[1.0]]).unwrap()
  assert_true(output_radial(target, 0, peers, VRS) is Err(Infeasible))
}

///|
test "splitting a converted panel across independent tables keeps external projections" {
  for f in [0.1, 0.0001, 1.0e-9] {
    let row = Dataset::new(["C"], [[2.0 * f, 2.0]], [[1.0]]).unwrap()
    let dual = Dataset::new(["C"], [[2.0]], [[2.0 * f, 2.0]]).unwrap()
    for b in [3.0, 0.5] {
      let peers = Dataset::new(
        ["A", "B", "D"],
        [[f, 3.0], [3.0 * f, 1.0], [21.112345678901234 * f, b]],
        [[2.0], [2.0], [0.5]],
      ).unwrap()
      for sample in [peers.select([0, 1]).unwrap(), peers] {
        let r = output_radial(row, 0, sample, VRS).unwrap()
        assert_eq(r.factor, 2.0)
        assert_eq(r.weights[0], 0.5)
        assert_eq(r.weights[1], 0.5)
        near(additive(row, 0, sample, VRS).unwrap().normalized_gain, 1.0)
      }
      let outputs = Dataset::new(["A", "B"], [[1.0], [1.0]], [
        [f, 3.0],
        [3.0 * f, 1.0],
      ]).unwrap()
      near(radial_refined(dual, 0, outputs, VRS).unwrap().factor, 0.5)
    }
  }
}

///|
test "adjacent mixed spellings in split tables keep both binding constraints" {
  // Half of B, half of A. D is not an interchangeable B.
  let f = 0.1
  let mid = 3.0 * f
  for (b, neighbor) in [(mid, 0.3), (0.3, mid)] {
    let row = Dataset::new(["T"], [[0.2, 2.0]], [[1.0]]).unwrap()
    let peers = Dataset::new(
      ["A", "B", "D"],
      [[f, 3.0], [b, 1.0], [neighbor, 1.5]],
      [[2.0], [2.0], [0.5]],
    ).unwrap()
    let r = radial_refined(row, 0, peers, VRS, output=true).unwrap()
    assert_eq(r.factor, 2.0)
    assert_eq(r.weights, [0.5, 0.5, 0.0])
    let t = Dataset::new(["T"], [[2.0]], [[0.2, 2.0]]).unwrap()
    let dual = Dataset::new(["A", "B", "D"], [[1.0], [1.0], [3.0]], [
      [f, 3.0],
      [b, 1.0],
      [neighbor, 0.5],
    ]).unwrap()
    let q = radial_refined(t, 0, dual, VRS).unwrap()
    assert_eq(q.factor, 0.5)
    assert_eq(q.weights, [0.5, 0.5, 0.0])
  }
}
