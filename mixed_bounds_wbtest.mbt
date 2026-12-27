///|
test "an external unit cannot change the decimal production frontier or ranks" {
  let x = [
    [0.34, 3.0],
    [0.36000000000000004, 1.0],
    [0.01, 100.0],
    [0.35000000000000003, 2.0],
  ]
  let d = Dataset::new(["A", "B", "C", "T"], x, [[2.0], [2.0], [0.25], [1.0]]).unwrap()
  let t = Dataset::new(["T"], [x[3]], [[1.0]]).unwrap()
  let abc = Dataset::new(["A", "B", "C"], [x[0], x[1], x[2]], [
    [2.0],
    [2.0],
    [0.25],
  ]).unwrap()
  // A/2+B/2 requires .35000000000000002 <= T in decimal, exactly T in
  // binary64. No convex combination can produce more than two units.
  for r in [abc, d, d.select([1, 0]).unwrap(), d.select([2, 1, 0]).unwrap()] {
    assert_eq(output_radial(t, 0, r, VRS).unwrap().factor, 2.0)
    assert_eq(radial_refined(d, 3, r, VRS, output=true).unwrap().factor, 2.0)
    near(additive(d, 3, r, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(t, 0, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let scores = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap()
  assert_eq(scores.rows[3].unit, "T")
  assert_eq(scores.rows[3].score, 0.5)
  assert_eq(scores.rows[3].rank, 4)
  assert_eq(super_efficiency(d, 3, VRS, output=true).unwrap().factor, 2.0)
  assert_eq(
    sensitivity(d, 3, d, VRS, output=true).unwrap().baseline.factor,
    2.0,
  )
  let below = Dataset::new(["T"], [[0.35, 2.0]], [[1.0]]).unwrap()
  assert_true(output_radial(below, 0, abc, VRS) is Err(Infeasible))
}

///|
test "mixed output units cannot remove an attainable input contraction" {
  // A/2+B/2 hits both output bounds exactly; the minimum cost is 1.
  let y = [
    [9.0e-6, 3.0],
    [1.0999999999999998e-5, 1.0],
    [1.0e-6, 0.75],
    [9.999999999999999e-6, 2.0],
  ]
  let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [3.0], [2.0]], y).unwrap()
  let t = Dataset::new(["T"], [[2.0]], [y[3]]).unwrap()
  let abc = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [
    y[0],
    y[1],
    y[2],
  ]).unwrap()
  for r in [abc, d, d.select([0, 1]).unwrap(), d.select([2, 0, 1]).unwrap()] {
    for mode in [VRS, NIRS] {
      assert_eq(input_radial(t, 0, r, mode).unwrap().factor, 0.5)
      assert_eq(radial_refined(d, 3, r, mode).unwrap().factor, 0.5)
      assert_eq(additive(d, 3, r, mode).unwrap().normalized_gain, 0.5)
      assert_eq(
        directional(t, 0, r, mode, [1.0], [0.0, 0.0]).unwrap().distance,
        0.5,
      )
    }
  }
  let above = Dataset::new(["T"], [[2.0]], [[1.0e-5, 2.0]]).unwrap()
  assert_true(input_radial(above, 0, abc, VRS) is Err(Infeasible))
}

///|
test "a competing tick cannot displace the adjacent decimal optimum" {
  // D can supply the missing grid point, but it cannot replace B in
  // the best mixture. A/2 + B/2 is feasible and attains the VRS bound.
  for (cost, gain) in [(3.0, 0.25), (1.5, 1.5)] {
    let inputs = [
      [0.34, 3.0],
      [0.36000000000000004, 1.0],
      [0.01, 100.0],
      [0.36, 1.0],
    ]
    let outputs = [
      [9.0e-6, 3.0],
      [1.0999999999999998e-5, 1.0],
      [1.0e-6, 0.75],
      [1.1e-5, 1.0],
    ]
    let supply = Dataset::new(["A", "B", "C", "D"], inputs, [
      [2.0],
      [2.0],
      [0.25],
      [gain],
    ]).unwrap()
    let demand = Dataset::new(
      ["A", "B", "C", "D"],
      [[1.0], [1.0], [3.0], [cost]],
      outputs,
    ).unwrap()
    let tx = Dataset::new(["T"], [[0.35000000000000003, 2.0]], [[1.0]]).unwrap()
    let ty = Dataset::new(["T"], [[2.0]], [[9.999999999999999e-6, 2.0]]).unwrap()
    for ids in [[0, 1, 2, 3], [0, 1, 2], [0, 1, 3], [0, 1]] {
      let r = supply.select(ids).unwrap()
      let q = demand.select(ids).unwrap()
      assert_eq(output_radial(tx, 0, r, VRS).unwrap().factor, 2.0)
      assert_eq(input_radial(ty, 0, q, VRS).unwrap().factor, 0.5)
      assert_eq(
        directional(tx, 0, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      assert_eq(additive(ty, 0, q, VRS).unwrap().normalized_gain, 0.5)
    }
  }
}

///|
test "an inactive neighboring reading cannot invalidate a measured midpoint" {
  let u = 0.1
  let t = Dataset::new(["T"], [[2.0]], [[3.0 * u, 2.0]]).unwrap()
  // A and B have the least cost and meet the two bounds at equal
  // weights. D either is dominated or loses to B on every other axis.
  for base in [u, 2.0 * u, 3.0 * u, 4.0 * u] {
    for shift in [-1L, 1L] {
      let next = (base.reinterpret_as_int64() + shift).reinterpret_as_double()
      let r = Dataset::new(["A", "B", "C", "D"], [[1.0], [1.0], [2.0], [3.0]], [
        [2.0 * u, 3.0],
        [4.0 * u, 1.0],
        [u, 3.5],
        [next, 0.75],
      ]).unwrap()
      for refs in [r, r.select([1, 0, 2]).unwrap()] {
        let sol = radial_refined(t, 0, refs, VRS).unwrap()
        assert_eq(sol.factor, 0.5)
        assert_eq(sol.weights[0], 0.5)
        assert_eq(sol.weights[1], 0.5)
        assert_eq(additive(t, 0, refs, VRS).unwrap().normalized_gain, 0.5)
      }
    }
  }
}

///|
test "both orientations evaluate strong efficiency in the same coordinates" {
  // No convex mixture can use C while keeping cost <= 1, irrespective
  // of whether C is dominated. Half each of A and B reaches the two
  // measured bounds with a unit surplus in the last output.
  for extra in [1.0, 3.0] {
    let d = Dataset::new(["T", "A", "B", "C"], [[1.0], [1.0], [1.0], [2.0]], [
      [3.0 * 0.1, 0.2, 1.0],
      [0.1, 0.3, 2.0],
      [0.5, 0.1, 2.0],
      [0.3, 0.2, extra],
    ]).unwrap()
    for output in [false, true] {
      let r = radial_refined(d, 0, d, VRS, output~).unwrap()
      assert_eq(r.factor, 1.0)
      assert_false(strongly_efficient(d, 0, r).unwrap())
      assert_eq(r.weights, [0.0, 0.5, 0.5, 0.0])
      assert_eq(r.output_slacks[2], 1.0)
      assert_eq(super_efficiency(d, 0, VRS, output~).unwrap().factor, 1.0)
    }
    assert_eq(additive(d, 0, d, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(d, 0, d, VRS, [0.0], [0.0, 0.0, 1.0]).unwrap().distance,
      1.0,
    )
  }
}

///|
test "a dominated earlier period cannot break a measured midpoint" {
  let past = Dataset::new(["C"], [[3.0]], [[0.3, 0.2]]).unwrap()
  let now = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
    [3.0 * 0.1, 0.2],
    [0.1, 0.3],
    [0.5, 0.1],
  ]).unwrap()
  for width in [1, 2] {
    let w = rolling_windows([past, now], width, VRS).unwrap()
    assert_eq(w[1].results[0].unwrap().factor, 0.5)
  }
}

///|
test "changing the returns constraint cannot erase a feasible convex mixture" {
  // At factor one, A and B in equal proportions give the measured
  // midpoint and a surplus of one. Their weights sum to exactly one,
  // hence this certificate must remain feasible for every relaxation.
  let d = Dataset::new(["T", "A", "B", "C"], [[1.0], [1.0], [1.0], [2.0]], [
    [3.0 * 0.1, 0.2, 1.0],
    [0.1, 0.3, 2.0],
    [0.5, 0.1, 2.0],
    [0.3, 0.2, 3.0],
  ]).unwrap()
  let r = d.select([1, 2, 3]).unwrap()
  for mode in [VRS, NIRS, NDRS, CRS] {
    assert_eq(input_radial(d, 0, r, mode).unwrap().factor, 1.0)
    assert_eq(output_radial(d, 0, r, mode).unwrap().factor, 1.0)
    assert_eq(additive(d, 0, r, mode).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(d, 0, r, mode, [0.0], [0.0, 0.0, 1.0]).unwrap().distance,
      1.0,
    )
  }
}

///|
test "the refined optimum and additive gain agree on an alias boundary" {
  let d = Dataset::new(
    ["A", "B", "C", "T"],
    [
      [0.09999999999999999, 3.0],
      [0.30000000000000004, 1.0],
      [0.1, 100.0],
      [0.2, 2.0],
    ],
    [[1.0, 2.0], [1.0, 2.0], [0.5, 0.5], [1.0, 1.0]],
  ).unwrap()
  // C cannot bind, and without it A and B require at least .200000000000000015.
  for output in [true, false] {
    let sol = radial_refined(d, 3, d, VRS, output~).unwrap()
    assert_eq(sol.factor, 1.0)
    assert_true(strongly_efficient(d, 3, sol).unwrap())
    assert_eq(sol.output_slacks, [0.0, 0.0])
  }
  assert_eq(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.0)
}

///|
test "a dominated competing grid cannot split identical radial bounds" {
  let d = Dataset::new(["H", "L"], [[0.2, 2.0], [0.2, 2.0]], [[2.0], [1.0]]).unwrap()
  let x = [
    [0.1, 3.0],
    [3.0 * 0.1, 1.0],
    [0.01, 100.0],
    [35.0 * 0.01, 4.0],
    [70.0 * 0.01, 5.0],
  ]
  let y = [[2.0], [2.0], [0.5], [0.5], [0.5]]
  let names = ["A", "B", "C", "D", "E"]
  for n in [3, 4, 5] {
    let r = Dataset::new(
      Array::makei(n, fn(i) { names[i] }),
      Array::makei(n, fn(i) { x[i] }),
      Array::makei(n, fn(i) { y[i] }),
    ).unwrap()
    for mode in [VRS, NDRS] {
      let results = evaluate(d, r, mode, output=true, refine=true)
      for i in [0, 1] {
        let sol = results[i].unwrap()
        assert_eq(sol.factor, if i == 0 { 1.0 } else { 2.0 })
        assert_eq(sol.weights[0], 0.5)
        assert_eq(sol.weights[1], 0.5)
        assert_eq(sol.projected_outputs, [2.0])
      }
      let s = summarize(results, output=true).unwrap()
      assert_eq(s.failures, 0)
      assert_eq(s.rows[1].score, 0.5)
      assert_eq(s.rows[1].rank, 2)
    }
  }
}

///|
test "the same tick mixture must clear every simultaneous bound" {
  // With A at (1,1), each of U,V separately clears one bound at the
  // midpoint. Neither a pair nor their mixture can clear both: x2+x3
  // would be 4.5. The literal midpoint of A and B is strictly feasible.
  for redundant in [false, true] {
    fn dims(x : Double, a : Double, b : Double) -> Array[Double] {
      if redundant {
        [x, a, b, a + b]
      } else {
        [x, a, b]
      }
    }
    let d = Dataset::new(
      ["A", "B", "U", "V", "T"],
      [
        dims(0.5, 1.0, 1.0),
        dims(0.10000000000000006, 3.0, 3.0),
        dims(0.1, 6.0, 1.0),
        dims(0.1, 1.0, 6.0),
        dims(0.30000000000000004, 2.0, 2.0),
      ],
      [[2.0], [2.0], [0.25], [0.25], [1.0]],
    ).unwrap()
    let sol = radial_refined(d, 4, d, VRS, output=true).unwrap()
    assert_eq(sol.factor, 2.0)
    assert_eq(sol.weights, [0.5, 0.5, 0.0, 0.0, 0.0])
    assert_eq(additive(d, 4, d, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(super_efficiency(d, 4, VRS, output=true).unwrap().factor, 2.0)
  }
}

///|
test "a redundant bound cannot supply evidence for an inactive measurement" {
  // x2+x3 <= 1 excludes C. For the other rows, x2 and x3 then require
  // equalities, so B has share 0.6 in every nontrivial A/B mixture.
  // In literal decimals this costs more than 0.2 on the first axis.
  for redundant in [false, true] {
    let x = [
      [0.05, 0.1, 0.9],
      [0.30000000000000004, 0.6, 0.4],
      [0.1, 0.30000000000000004, 2.0],
      [0.2, 0.4, 0.6],
    ]
    if redundant {
      for i, v in [1.0, 1.0, 2.0, 1.0] {
        x[i].push(v)
      }
    }
    let d = Dataset::new(["A", "B", "C", "T"], x, [[2.0], [2.0], [0.5], [1.0]]).unwrap()
    let results = evaluate(d, d, VRS, output=true, refine=true)
    assert_eq(results[3].unwrap().factor, 1.0)
    let summary = summarize(results, output=true).unwrap()
    assert_eq(summary.rows.map(fn(row) { row.unit }), ["A", "B", "T", "C"])
    assert_eq(summary.rows[2].score, 1.0)
    assert_eq(summary.rows[2].rank, 1)
    assert_eq(summary.rows[3].score, 0.25)
  }
}

///|
test "a split reference keeps a feasible direction when the weight sum relaxes" {
  let t = Dataset::new(["T"], [[1.0, 2.0]], [[0.2, 2.0]]).unwrap()
  let r = Dataset::new(["A", "B", "C"], [[1.0, 1.0], [1.0, 1.0], [2.0, 3.0]], [
    [0.09999999999999999, 3.0],
    [0.30000000000000004, 1.0],
    [0.1, 0.5],
  ]).unwrap()
  for mode in [VRS, NIRS] {
    let sol = directional(t, 0, r, mode, [0.0, 1.0], [0.0, 0.0]).unwrap()
    assert_eq(sol.distance, 0.5)
    near(additive(t, 0, r, mode).unwrap().normalized_gain, 0.5)
  }
}

///|
test "an off-grid target is independent of unrelated evaluation rows" {
  // A and B are the only peers. Both decimal and binary midpoints are
  // exactly (0.45,2). A unit observed elsewhere in an evaluation batch
  // must not replace 0.4 or 0.5 with multiples of binary64 0.1.
  let ids = ["T", "P", "Q", "R"]
  let r = Dataset::new(["A", "B"], [[0.4, 3.0], [0.5, 1.0]], [[2.0], [2.0]]).unwrap()
  let t = Dataset::new(["T"], [[0.45, 2.0]], [[1.0]]).unwrap()
  let d = Dataset::new(
    ids,
    [[0.45, 2.0], [0.1, 3.0], [3.0 * 0.1, 2.0], [0.5, 1.0]],
    [[1.0], [1.0], [1.0], [1.0]],
  ).unwrap()
  for v in [t, d, d.select([0]).unwrap()] {
    for mode in [VRS, NDRS] {
      let sol = radial_refined(v, 0, r, mode, output=true).unwrap()
      assert_eq(sol.factor, 2.0)
      assert_eq(sol.weights, [0.5, 0.5])
      assert_eq(additive(v, 0, r, mode).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(v, 0, r, mode, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
  // A step rounded down instead of up can cause the dual failure.
  let out = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [4.0e-6, 3.0],
    [6.0e-6, 1.0],
  ]).unwrap()
  let demand = Dataset::new(ids, [[2.0], [2.0], [2.0], [2.0]], [
    [5.0e-6, 2.0],
    [1.0e-6, 3.0],
    [10.0 * 1.0e-6, 2.0],
    [11.0 * 1.0e-6, 1.0],
  ]).unwrap()
  assert_eq(demand.base_grid.y[0].step, Some(1.0e-6))
  assert_eq(input_radial(demand, 0, out, VRS).unwrap().factor, 0.5)
}

///|
test "a one-ulp tradeoff cannot evict an observed product from its frontier" {
  // D has a better second coordinate but cannot produce the best output
  // or cost. It does not replace B as evidence for the multiplication
  // grid. The unchanged half mixture reaches the global optimum.
  for (second, dual) in [(0.9999999999999999, 1.0000000000000002), (0.5, 1.5)] {
    let u = 1.0e-6
    let ids = ["A", "B", "T", "D"]
    let d = Dataset::new(
      ids,
      [[0.1, 3.0], [3.0 * 0.1, 1.0], [0.2, 2.0], [0.3, second]],
      [[2.0], [2.0], [1.0], [0.5]],
    ).unwrap()
    let q = Dataset::new(ids, [[1.0], [1.0], [2.0], [3.0]], [
      [u, 3.0],
      [5.0 * u, 1.0],
      [3.0 * u, 2.0],
      [5.0e-6, dual],
    ]).unwrap()
    let t = Dataset::new(["T"], [[0.2, 2.0]], [[1.0]]).unwrap()
    let v = Dataset::new(["T"], [[2.0]], [[3.0 * u, 2.0]]).unwrap()
    for (data, i) in [(t, 0), (d, 2)] {
      let sol = radial_refined(data, i, d, VRS, output=true).unwrap()
      assert_eq(sol.factor, 2.0)
      assert_eq(sol.weights, [0.5, 0.5, 0.0, 0.0])
      assert_eq(additive(data, i, d, VRS).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(data, i, d, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
    for (data, i) in [(v, 0), (q, 2)] {
      let sol = radial_refined(data, i, q, VRS).unwrap()
      assert_eq(sol.factor, 0.5)
      assert_eq(sol.weights, [0.5, 0.5, 0.0, 0.0])
    }
  }
}

///|
test "a neighbor of an unrelated tick cannot veto two frontier readings" {
  // B is a multiplication witness. D can trade off the second input,
  // but is nowhere near the first-coordinate midpoint of A and B.
  for n in [4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0] {
    let x = n * 0.1
    for shift in [-1L, 1L] {
      let v = (x.reinterpret_as_int64() + shift).reinterpret_as_double()
      let d = Dataset::new(
        ["A", "B", "T", "D"],
        [[0.1, 3.0], [0.1 * 3.0, 1.0], [0.2, 2.0], [v, 0.5]],
        [[2.0], [2.0], [1.0], [0.5]],
      ).unwrap()
      let r = d.select([3, 1, 0]).unwrap()
      let a = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(a.factor, 2.0)
      assert_eq(a.weights, [0.0, 0.5, 0.5])
      assert_eq(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
      assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(d, 2, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a farther product cannot move an independent adjacent decimal bound" {
  // B and A reach 9.999999999999999e-6 exactly in decimal. Although D
  // brackets T together with A, that pair raises cost and cannot make
  // B evidence for the unobserved product 11 * 1e-6.
  let t = Dataset::new(["T"], [[2.0]], [[9.999999999999999e-6, 2.0]]).unwrap()
  for d in [1.2e-5, 1.3e-5] {
    let r = Dataset::new(["A", "B", "C", "D"], [[1.0], [1.0], [3.0], [3.0]], [
      [9.0e-6, 3.0],
      [1.0999999999999998e-5, 1.0],
      [1.0e-6, 0.75],
      [d, 0.5],
    ]).unwrap()
    let a = input_radial(t, 0, r, VRS).unwrap()
    assert_eq(a.factor, 0.5)
    assert_eq(a.weights, [0.5, 0.5, 0.0, 0.0])
    assert_eq(additive(t, 0, r, VRS).unwrap().normalized_gain, 0.5)
  }
}

///|
test "a better secondary bound does not move the decimal optimum" {
  // B reaches the maximum output at an equal split with A. The lower
  // output of D cannot attain it, even with one ulp less second input.
  let t = Dataset::new(["T"], [[0.35000000000000003, 2.0]], [[1.0]]).unwrap()
  for second in [0.9999999999999999, 0.5] {
    for raw in [0.36, 0.37] {
      let r = Dataset::new(
        ["A", "B", "C", "D"],
        [[0.34, 3.0], [0.36000000000000004, 1.0], [0.01, 100.0], [raw, second]],
        [[2.0], [2.0], [0.25], [0.25]],
      ).unwrap()
      let a = output_radial(t, 0, r, VRS).unwrap()
      assert_eq(a.factor, 2.0)
      assert_eq(a.weights[2], 0.0)
      assert_eq(a.weights[3], 0.0)
      assert_eq(radial_refined(t, 0, r, VRS, output=true).unwrap().factor, 2.0)
    }
  }
}

///|
test "a worse copy before the bracketing witness cannot veto interpolation" {
  let t = Dataset::new(["T"], [[2.0]], [[3.0 * 0.1, 2.0]]).unwrap()
  let rows = [
    [0.1, 3.0],
    [0.5, 1.0],
    [0.49999999999999994, 1.0000000000000002],
    [0.5, 0.5],
  ]
  for (i, j) in [(1, 3), (3, 1)] {
    let cost = [[1.0], [1.0], [4.0], [5.0]]
    let r = Dataset::new(
      ["A", "B", "C", "D"],
      [cost[0], cost[i], cost[2], cost[j]],
      [rows[0], rows[i], rows[2], rows[j]],
    ).unwrap()
    let a = radial_refined(t, 0, r, VRS).unwrap()
    assert_eq(a.factor, 0.5)
    assert_eq(a.weights[0], 0.5)
    assert_eq(a.weights[i], 0.5)
    assert_eq(a.weights[j], 0.0)
  }
}

///|
test "an unrelated adjacent measurement cannot reverse external feasibility" {
  // The two readings at cost one reach the measured midpoint
  // with equal shares, regardless of the radial scalar. D is beside an
  // unobserved tick inside or outside the bracket, never an endpoint.
  let t = Dataset::new(
    ["a", "b"],
    [[1.0], [2.0]],
    Array::make(2, [3.0 * 0.1, 2.0]),
  ).unwrap()
  for d in [[0.20000000000000004, 2.0], [0.6, 0.25], [0.7, 0.5]] {
    let r = Dataset::new(["A", "B", "D"], [[1.0], [1.0], [4.0]], [
      [0.1, 3.0],
      [0.5, 1.0],
      d,
    ]).unwrap()
    for mode in [VRS, NIRS] {
      let scores = evaluate(t, r, mode, refine=true)
      for i, factor in [1.0, 0.5] {
        let a = scores[i].unwrap()
        assert_eq(a.factor, factor)
        assert_eq(a.weights, [0.5, 0.5, 0.0])
        assert_eq(input_radial(t, i, r, mode).unwrap().factor, factor)
      }
    }
  }
}

///|
test "a weak exact tick cannot hide a different bracketing observation" {
  // D has a worse cost and smaller outputs than C. An endpoint at 0.5
  // supports the midpoint regardless of whether D is inside the bracket
  // or outside it. Reconstruct the tables, not just a retained selection.
  let t = Dataset::new(
    ["a", "b"],
    [[1.0], [2.0]],
    Array::make(2, [3.0 * 0.1, 2.0]),
  ).unwrap()
  for n in [2.0, 4.0, 6.0, 8.0] {
    let product = n * 0.1
    let adjacent = (product.reinterpret_as_int64() + 1L).reinterpret_as_double()
    let a = [0.1, 3.0]
    let b = [0.5, 1.0]
    let c = [adjacent, 1.25]
    let d = [product, 1.0]
    for (i, j) in [(0, 3), (3, 0)] {
      let costs = [[1.0], [1.0], [2.0], [3.0]]
      let rows = [a, b, c, d]
      let r = Dataset::new(
        ["A", "B", "C", "D"],
        [costs[i], costs[1], costs[2], costs[j]],
        [rows[i], b, c, rows[j]],
      ).unwrap()
      for mode in [VRS, NIRS] {
        for k, factor in [1.0, 0.5] {
          let sol = radial_refined(t, k, r, mode).unwrap()
          assert_eq(sol.factor, factor)
          assert_eq(sol.weights[i], 0.5)
          assert_eq(sol.weights[1], 0.5)
          assert_eq(sol.weights[j], 0.0)
        }
      }
    }
  }
}

///|
test "a feasible decimal projection survives product evidence several ulps away" {
  // A and B at half weight require at most 0.300000000000000035 in
  // decimal. 3 * 0.1 is 0.30000000000000004. C corroborates the grid
  // but substituting C for B would reduce attainable output to 1.125.
  let t = Dataset::new(["H", "L"], Array::make(2, [3.0 * 0.1, 2.0]), [
    [2.0],
    [1.0],
  ]).unwrap()
  for v in [0.10000000000000003, 0.10000000000000005, 0.10000000000000007] {
    let r = Dataset::new(["A", "B", "C"], [[0.5, 1.0], [v, 3.0], [0.1, 3.0]], [
      [2.0],
      [2.0],
      [0.25],
    ]).unwrap()
    for mode in [VRS, NDRS] {
      for k, expected in [1.0, 2.0] {
        let sol = radial_refined(t, k, r, mode, output=true).unwrap()
        assert_eq(sol.factor, expected)
        assert_eq(sol.weights[2], 0.0)
        assert_eq(output_radial(t, k, r, mode).unwrap().factor, expected)
      }
    }
  }
}

///|
test "relaxing a third output cannot destroy an exact product projection" {
  // D is cheaper but below the required midpoint. A and B are still
  // feasible in equal shares when the last requirement drops from 2 to 1.
  let v = 3.0 * 0.1
  let d = Dataset::new(
    ["A", "B", "D", "strict", "loose"],
    [[1.0], [1.0], [0.5], [2.0], [2.0]],
    [
      [0.1, 3.0, 2.0],
      [0.5, 1.0, 2.0],
      [0.20000000000000004, 2.0, 1.0],
      [v, 2.0, 2.0],
      [v, 2.0, 1.0],
    ],
  ).unwrap()
  let t = Dataset::new(["strict", "loose"], [[2.0], [2.0]], [
    [v, 2.0, 2.0],
    [v, 2.0, 1.0],
  ]).unwrap()
  let r = d.select([0, 1, 2]).unwrap()
  for mode in [VRS, NIRS] {
    for i in [0, 1] {
      let sol = radial_refined(t, i, r, mode).unwrap()
      assert_eq(sol.factor, 0.5)
      assert_eq(sol.weights, [0.5, 0.5, 0.0])
      assert_eq(input_radial(d, i + 3, d, mode).unwrap().factor, 0.5)
      assert_eq(super_efficiency(d, i + 3, mode).unwrap().factor, 0.5)
    }
  }
}

///|
test "a weaker literal mixture cannot reverse the order of radial costs" {
  // On the measured first axis the second output forces shares 2:1.
  // An inferior literal mixture becomes feasible as the budget grows;
  // it cannot change the least attainable cost, even for unequal prices.
  for
    (a, c, d, y) in [
      (4.0, 0.10000000000000003, 4.0, 3.0),
      (7.0, 0.3, 5.000000000000001, 5.0),
    ] {
    let t = Dataset::new(
      ["a", "b", "c", "d", "e", "f"],
      [[0.5], [1.5], [1.6], [1.9], [2.0], [3.0]],
      Array::make(6, [3.0 * 0.1, y]),
    ).unwrap()
    for (b, z) in [(1.0, 2.0), (1.0, 4.0), (2.0, 4.0)] {
      let r = Dataset::new(["A", "B", "D"], [[1.0], [b], [z]], [
        [0.1, a],
        [7.0 * 0.1, 1.0],
        [c, d],
      ]).unwrap()
      for mode in [VRS, NIRS] {
        let results = evaluate(t, r, mode, refine=true)
        let report = summarize(results).unwrap()
        for i, x in [0.5, 1.5, 1.6, 1.9, 2.0, 3.0] {
          let s = results[i].unwrap()
          assert_true((s.factor * x - (2.0 + b) / 3.0).abs() < 1.0e-14)
          assert_eq(report.rows[i].rank, i + 1)
          assert_eq(s.weights, [2.0 / 3.0, 1.0 / 3.0, 0.0])
          let raw = input_radial(t, i, r, mode).unwrap()
          assert_eq(raw.factor, s.factor)
          assert_true(
            input_radial(t, i, r, mode, budget=raw.iterations - 1)
            is Err(IterationLimit),
          )
          assert_eq(
            input_radial(t, i, r, mode, budget=raw.iterations).unwrap().factor,
            s.factor,
          )
        }
      }
    }
  }
}

///|
test "an unchanged radial level cannot veto a feasible unequal interpolation" {
  // In the first panel B takes 5/12 at the tick boundary. The cheaper
  // endpoint D can replace A. In the dual panel B takes 2/5 and D can
  // replace A with greater yield. These optima do not depend on whether
  // the unscaled target itself admits the exact A/B certificate.
  let u = 1.0e-6
  let ids = ["A", "B", "D"]
  let r = Dataset::new(ids, [[1.0], [4.0], [0.125]], [
    [0.1, 13.0],
    [13.0 * 0.1, 1.0],
    [0.10000000000000005, 13.0],
  ]).unwrap()
  let q = Dataset::new(
    ids,
    [[u, 11.0], [11.0 * u, 1.0], [9.999999999999997e-7, 11.0]],
    [[1.0], [1.0], [4.0]],
  ).unwrap()
  for k in [0.5, 1.0, 1.6, 2.0, 5.0] {
    let tx = Dataset::new(["T"], [[k]], [[6.0 * 0.1, 8.0]]).unwrap()
    let ty = Dataset::new(["T"], [[5.0 * u, 7.0]], [[k]]).unwrap()
    for refine in [false, true] {
      let x = evaluate(tx, r, VRS, refine~)[0].unwrap()
      let y = evaluate(ty, q, VRS, refine~, output=true)[0].unwrap()
      assert_true((x.factor * k - 167.0 / 96.0).abs() < 1.0e-14)
      assert_true((y.factor * k - 2.8).abs() < 1.0e-14)
      assert_true((x.weights[1] - 5.0 / 12.0).abs() < 1.0e-14)
      assert_true((y.weights[1] - 0.4).abs() < 1.0e-14)
      assert_eq(x.weights[0], 0.0)
      assert_eq(y.weights[0], 0.0)
    }
  }
}

///|
test "one set of weights must work after all partial columns are converted" {
  // A and B at half weight meet all three bounds in the decimal model.
  // Neither A/B nor A/C alone witnesses both tick conversions at once.
  let v = 3.0 * 0.1
  let z = 0.10000000000000003
  let t = Dataset::new(["T"], [[v, v, 2.0]], [[1.0]]).unwrap()
  for c in [0.25, 2.0] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[0.5, 0.5, 1.0], [z, 0.1, 3.0], [0.1, z, 3.0]],
      [[2.0], [2.0], [c]],
    ).unwrap()
    assert_eq(output_radial(t, 0, r, VRS).unwrap().factor, 2.0)
    assert_eq(radial_refined(t, 0, r, VRS, output=true).unwrap().factor, 2.0)
    near(additive(t, 0, r, VRS).unwrap().normalized_gain, 1.0)
  }
}

///|
test "a matching input vector can supply a complementary output" {
  // Budget 2 forces A to have at least as much mass as B and C together.
  // Hence 2 Y1 + 3 Y2 <= 15: A offsets the excess of C. The
  // equal shares of A,C,D attain (3,3) under both decimal input bounds.
  let v = 3.0 * 0.1
  let t = Dataset::new(["T"], [[v, 2.0]], [[1.0, 1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [[0.5, 1.0], [0.1, 3.0], [0.10000000000000005, 3.0], [v, 2.0]],
    [[2.0, 2.0], [2.0, 2.0], [1.0, 6.0], [6.0, 1.0]],
  ).unwrap()
  for refine in [false, true] {
    let sol = evaluate(t, r, VRS, output=true, refine~)[0].unwrap()
    assert_eq(sol.factor, 3.0)
    assert_eq(sol.weights, [1.0 / 3.0, 0.0, 1.0 / 3.0, 1.0 / 3.0])
  }
}

///|
test "an off-grid relaxation cannot erase a witnessed reference unit" {
  // 11b >= 8 from the second bound, and 1+11b <= 9 from the first
  // in tenths. The predecessor of 0.9 is strictly too small.
  let r = Dataset::new(["A", "B"], [[0.1, 12.0], [12.0 * 0.1, 1.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let t = Dataset::new(
    ["low", "exact", "high"],
    [[0.8999999999999999, 4.0], [0.9, 4.0], [0.9000000000000001, 4.0]],
    [[1.0], [1.0], [1.0]],
  ).unwrap()
  for
    refs in [
      r,
      Dataset::new(
        ["A", "B", "C"],
        [[0.1, 12.0], [12.0 * 0.1, 1.0], [2.45, 3.0]],
        [[2.0], [2.0], [0.5]],
      ).unwrap(),
    ] {
    for mode in [VRS, NDRS] {
      for refine in [false, true] {
        let sol = evaluate(t, refs, mode, output=true, refine~)
        assert_true(sol[0] is Err(Infeasible))
        assert_eq(sol[1].unwrap().factor, 2.0)
        near(sol[2].unwrap().factor, 2.0)
      }
    }
  }
}

///|
test "dominated readings cannot override a strict bound on a complete frontier" {
  // At the second bound, the best first coordinate is exactly halfway
  // between the two measured endpoints. Literal rounding of the product
  // would incorrectly admit one more representable value on each side.
  let names = ["A", "B", "C"]
  let ri = Dataset::new(names, [[2.0], [2.0], [10.0]], [
    [0.1, 17.0],
    [17.0 * 0.1, 1.0],
    [0.085, 1.0],
  ]).unwrap()
  let ti = Dataset::new(["mid", "above"], [[3.0], [3.0]], [
    [0.9, 9.0],
    [0.9000000000000001, 9.0],
  ]).unwrap()
  let u = 1.0e-7
  let mid = 7.0 * u
  let below = (mid.reinterpret_as_int64() - 1L).reinterpret_as_double()
  let ro = Dataset::new(names, [[u, 13.0], [13.0 * u, 1.0], [1.35 * u, 14.0]], [
    [2.0],
    [2.0],
    [0.5],
  ]).unwrap()
  let to = Dataset::new(["mid", "below"], [[mid, 7.0], [below, 7.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  for (t, r, output) in [(ti, ri, false), (to, ro, true)] {
    for refine in [false, true] {
      let results = evaluate(t, r, VRS, output~, refine~)
      assert_eq(results[0].unwrap().weights, [0.5, 0.5, 0.0])
      assert_true(results[1] is Err(Infeasible))
      assert_true(additive(t, 1, r, VRS) is Err(Infeasible))
    }
  }
}

///|
test "a constant output cannot hide the loss of a second output" {
  let v = 3.0 * 0.1
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.5, 1.0, 2.0], [0.10000000000000003, 3.0, 2.0], [0.1, 3.0, 3.0]],
    [[1.0, 2.0], [1.0, 2.0], [1.0, 1.0]],
  ).unwrap()
  // Half of A and half of B achieve both output caps. A constant first
  // column must not hide a fall in the second from 2 to 1.5.
  for k in [2.0, 2.5, 3.0] {
    let t = Dataset::new(["T"], [[v, 2.0, k]], [[1.0, 2.0]]).unwrap()
    let sol = radial_refined(t, 0, r, VRS, output=true).unwrap()
    assert_eq(sol.factor, 1.0)
    assert_eq(sol.weights[2], 0.0)
    assert_eq(
      directional(t, 0, r, VRS, [0.0, 0.0, 0.0], [1.0, 1.0]).unwrap().distance,
      0.0,
    )
    near(additive(t, 0, r, VRS).unwrap().normalized_gain, (k - 2.0) / k)
  }
}

///|
test "nested budgets retain complementary production and the dominance ranking" {
  let v = 3.0 * 0.1
  let x = [
    [0.5, 1.0, 1.0],
    [0.1, 3.0, 1.0],
    [0.10000000000000005, 3.0, 1.0],
    [v, 2.0, 3.0],
  ]
  let r = Dataset::new(["A", "B", "C", "D"], x, [
    [1.0, 11.0],
    [1.0, 1.0],
    [3.0, 4.0],
    [2.0, 6.0],
  ]).unwrap()
  // Equal shares of A and C produce (2, 7.5) for both targets. D
  // ties their normalized bottleneck but cannot supply as much Y2.
  let t = Dataset::new(["P", "Q"], [[v, 2.0, 1.0], [v, 2.0, 3.0]], [
    [1.0, 6.0],
    [1.0, 5.0],
  ]).unwrap()
  for refine in [false, true] {
    let rows = evaluate(t, r, VRS, output=true, refine~)
    assert_eq(rows[0].unwrap().factor, 1.25)
    assert_eq(rows[1].unwrap().factor, 1.5)
    assert_eq(summarize(rows).unwrap().rows[0].rank, 1)
  }
  // No constant or repeated column. The same two peers now produce
  // (6.5, 3, 3), a ray distinct from either normalized optimum.
  let r3 = Dataset::new(["A", "B", "C", "D"], x, [
    [3.0, 4.0, 2.0],
    [2.0, 9.0, 2.0],
    [10.0, 2.0, 4.0],
    [1.0, 7.0, 2.0],
  ]).unwrap()
  let t3 = Dataset::new(["P"], [[v, 2.0, 1.0]], [[6.5, 3.0, 3.0]]).unwrap()
  let sol = radial_refined(t3, 0, r3, VRS, output=true).unwrap()
  assert_eq(sol.factor, 1.0)
  assert_eq(sol.weights, [0.5, 0.0, 0.5, 0.0])
  assert_true(output_radial(t3, 0, r3, VRS, budget=0) is Err(IterationLimit))
}

///|
test "loosening a third output preserves the attainable two-input vector" {
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [[4.0, 1.0], [4.0, 1.0], [1.0, 2.0], [4.0, 1.0]],
    [
      [0.1, 12.0, 1.0],
      [1.1, 2.0, 1.0],
      [12.0 * 0.1, 0.9999999999999999, 0.5],
      [0.05, 1.0, 1.0],
    ],
  ).unwrap()
  // A:B = 2:3 meets both measured outputs and attains the reference
  // minimum of 1 on the second input. C cannot improve that bound.
  for k in [1.0, 0.75, 0.5] {
    let t = Dataset::new(["T"], [[4.0, 1.0]], [[7.0 * 0.1, 6.0, k]]).unwrap()
    assert_eq(input_radial(t, 0, r, VRS).unwrap().factor, 1.0)
    let sol = radial_refined(t, 0, r, VRS).unwrap()
    assert_eq(sol.weights, [0.4, 0.6, 0.0, 0.0])
    assert_true(
      radial_refined(t, 0, r, VRS, budget=sol.iterations - 1)
      is Err(IterationLimit),
    )
  }
}

///|
test "two incomparable frontiers retain the attainable output ray" {
  // A and C at half weight produce (2,6) with the decimal inputs.
  // Every peer satisfies 6*y2 <= 5*x2 + 1, so y2 is at most 6.
  let u = 7.0 * 0.1
  let d = Dataset::new(
    ["A", "B", "C", "D", "P", "Q"],
    [
      [1.3, 1.0, 1.0],
      [0.1, 13.0, 1.0],
      [0.4 - 0.3, 13.0, 1.0],
      [12.0 * 0.1, 2.0, 3.0],
      [u, 7.0, 1.0],
      [u, 7.0, 3.0],
    ],
    [[3.0, 1.0], [1.0, 3.0], [1.0, 11.0], [5.0, 1.0], [1.0, 3.0], [1.0, 3.0]],
  ).unwrap()
  for r in [d, d.select([3, 1, 0, 2]).unwrap()] {
    for refine in [false, true] {
      let rows = evaluate(d, r, VRS, output=true, refine~)
      let report = summarize(rows, output=true).unwrap()
      assert_eq(rows[4].unwrap().factor, 2.0)
      assert_eq(rows[5].unwrap().factor, 2.0)
      assert_eq(report.rows[4].rank, report.rows[5].rank)
      assert_eq(rows[5].unwrap().projected_outputs, [2.0, 6.0])
    }
  }
}

///|
test "neither projection can borrow a coefficient from the other convention" {
  let v = 3.0 * 0.1
  let d = Dataset::new(
    ["A", "B", "C", "P", "Q"],
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 2.0], [2.0, 2.0]],
    [
      [0.1, 7.0, 1.0],
      [7.0 * 0.1, 1.0, 2.0],
      [0.012499999999999999, 7.875, 2.0],
      [v, 5.0, 2.0],
      [v, 5.0, 1.0],
    ],
  ).unwrap()
  // With the third demand at 2, a=0 forces c >= 32/55. At 1,
  // y2 gives b <= 1/3 + 7c/48. Substitution into the exact decimal
  // y1 constraint gives c >= 80/163, hence theta >= 243/326.
  // Combining the best spelling of each peer would yield a false 0.7.
  for r in [d, d.select([0, 1, 2]).unwrap()] {
    for refine in [false, true] {
      let rows = evaluate(d, r, VRS, refine~)
      assert_eq(rows[3].unwrap().factor, 87.0 / 110.0)
      assert_eq(rows[4].unwrap().factor, 243.0 / 326.0)
      assert_eq(rows[4].unwrap().weights[2], 80.0 / 163.0)
      let report = summarize(rows).unwrap()
      assert_true(report.rows[3].rank < report.rows[4].rank)
    }
  }
}

///|
test "moving onto the tick retains a fractional frontier intersection" {
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.1, 12.0, 1.0], [12.0 * 0.1, 1.0, 111.0], [0.15, 12.0, 111.0]],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  // The last two columns fix 11b = 8 - 1e-15. A strictly dominates C.
  // The first projection therefore uses exactly 0.8999999999999999.
  for x in [0.8999999999999999, 0.9, 0.9000000000000001] {
    let t = Dataset::new(["T"], [[x, 4.000000000000001, 80.99999999999999]], [
      [1.0],
    ]).unwrap()
    for mode in [VRS, NDRS] {
      let s = radial_refined(t, 0, r, mode, output=true).unwrap()
      assert_eq(s.factor, 2.0)
      assert_eq(s.weights[2], 0.0)
      assert_eq(
        directional(t, 0, r, mode, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a literal bound accepts strict slack in the same panel" {
  let h = 4.000000000000001
  let k = 80.99999999999999
  let d = Dataset::new(
    ["A", "B", "P", "Q"],
    [
      [0.1, 12.0, 1.0],
      [12.0 * 0.1, 1.0, 111.0],
      [0.8999999999999999, h, k],
      [0.9, h, k],
    ],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  // The last two bounds fix B's share at (8-1e-15)/11. P uses
  // exactly its budget. Q has slack and cannot use equality instead.
  for r in [d, d.select([0, 1]).unwrap(), d.select([3, 1, 2, 0]).unwrap()] {
    for refine in [true, false] {
      let batch = evaluate(d, r, VRS, output=true, refine~)
      let report = summarize(batch, output=true).unwrap()
      for i in [2, 3] {
        assert_eq(batch[i].unwrap().factor, 2.0)
        assert_eq(report.rows[i].rank, 3)
        assert_eq(
          directional(d, i, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
          1.0,
        )
        near(additive(d, i, r, VRS).unwrap().normalized_gain, 1.0)
      }
    }
  }
}

///|
test "a tradeoff across output rays uses one convex technology" {
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.1, 13.0], [0.9000000000000001, 5.0], [12.0 * 0.1, 2.0]],
    [[1.0, 1.0], [1.0, 5.0], [12.0, 1.0]],
  ).unwrap()
  let t = Dataset::new(
    ["P", "M", "Q", "interior"],
    Array::make(4, [7.0 * 0.1, 7.0]),
    [[1.0, 4.0], [6.0, 1.5], [7.0, 1.0], [3.2, 2.9]],
  ).unwrap()
  // The two input inequalities imply c <= 2/5, with equality for
  // (a,b,c)=(2/5,1/5,2/5). Thus y1<=5.4 and y2=1.8 there.
  // The interior point uses (13/40,19/40,1/5) in the same model.
  for refine in [true, false] {
    let rows = evaluate(t, r, VRS, output=true, refine~)
    let p = rows[0].unwrap().factor
    let m = rows[1].unwrap().factor
    let q = rows[2].unwrap().factor
    near(p, 1.0)
    near(m, 0.9)
    near(q, 5.4 / 7.0)
    assert_true(m >= p.min(q))
    near(rows[3].unwrap().factor, 1.0)
    near(additive(t, 3, r, VRS).unwrap().normalized_gain, 0.0)
    near(
      directional(t, 3, r, VRS, [0.0, 0.0], [1.0, 1.0]).unwrap().distance,
      0.0,
    )
  }
}

///|
test "direction and additive gains retain the same incomparable projection" {
  let d = Dataset::new(
    ["A", "B", "C", "P", "Q", "dominated"],
    [[2.0, 4.0], [2.0, 4.0], [3.0, 1.0], [4.0, 6.0], [4.0, 7.0], [4.0, 1000.0]],
    [
      [0.1, 7.0],
      [7.0 * 0.1, 1.0],
      [0.012499999999999999, 7.875],
      [3.0 * 0.1, 5.0],
      [3.0 * 0.1, 5.0],
      [0.1, 1.0],
    ],
  ).unwrap()
  // B:C=23:32 minimizes x2 while meeting both output demands.
  // The same combination maximizes normalized gain for both rows.
  for r in [d, d.select([0, 1, 2, 3, 4]).unwrap(), d.select([2, 1, 0]).unwrap()] {
    for i in [3, 4] {
      let distance = 1.0 - 124.0 / (55.0 * d.xs[i][1])
      let dir = directional(d, i, r, VRS, [0.0, 1.0], [0.0, 0.0]).unwrap()
      near(dir.distance, distance)
      near(dir.projected_inputs[0], 142.0 / 55.0)
      near(dir.projected_inputs[1], 124.0 / 55.0)
      let a = additive(d, i, r, VRS).unwrap()
      near(a.normalized_gain, distance + 1.0 - 142.0 / 220.0)
      assert_eq(a.target.weights, dir.weights)
      assert_true(
        additive(d, i, r, VRS, budget=a.target.iterations - 1)
        is Err(IterationLimit),
      )
    }
  }
}

///|
test "strictly redundant input bounds cannot price a change of output frontier" {
  for
    (a, b, bb, cb, y, t, expected) in [
      (2.0, 1.0, 1.0, 2.0, 10.0, 4.0, 1.35),
      (1.0, 2.0, 1.0, 2.0, 3.0, 3.0, 1.8),
      (1.0, 1.0, 2.0, 1.0, 3.0, 3.0, 2.0),
    ] {
    let d = Dataset::new(
      ["A", "B", "C", "P", "Q"],
      [
        [0.1, 13.0, a, b],
        [0.9000000000000001, 5.0, 2.0, bb],
        [12.0 * 0.1, 2.0, 1.0, cb],
        [7.0 * 0.1, 7.0, 3.0, 4.0],
        [7.0 * 0.1, 7.0, 5.0, 4.0],
      ],
      [[1.0, 2.0], [1.0, y], [12.0, 2.0], [t, 1.0], [t, 1.0]],
    ).unwrap()
    // In the first two panels the auxiliary axes disagree, hence the
    // decimal optimum c=2/5, y1=5.4. In the last, both prefer the grid:
    // b=0 gives y2=2, y1=7. No peer needs more than 2 on either axis.
    for r in [d, d.select([2, 1, 0]).unwrap()] {
      for refine in [false, true] {
        let rows = evaluate(d, r, VRS, output=true, refine~)
        let summary = summarize(rows, output=true).unwrap()
        for i in [3, 4] {
          assert_eq(rows[i].unwrap().factor, expected)
          near(
            rows[i].unwrap().projected_outputs[0],
            if expected == 2.0 {
              7.0
            } else {
              5.4
            },
          )
          near(
            directional(d, i, r, VRS, [0.0, 0.0, 0.0, 0.0], [1.0, 1.0]).unwrap().distance,
            expected - 1.0,
          )
        }
        assert_eq(rows[3].unwrap().factor, rows[4].unwrap().factor)
        assert_eq(summary.rows[3].rank, summary.rows[4].rank)
      }
    }
  }
}

///|
test "a redundant demand cannot change the price of a mixed output edge" {
  let d = Dataset::new(
    ["A", "B", "C", "P", "Q"],
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 2.0], [2.0, 2.0]],
    [
      [0.1, 7.0, 6.0, 2.0],
      [7.0 * 0.1, 1.0, 6.0, 2.0],
      [0.012499999999999999, 7.875, 3.0, 4.0],
      [3.0 * 0.1, 5.0, 2.0, 1.0],
      [3.0 * 0.1, 5.0, 1.0, 1.0],
    ],
  ).unwrap()
  // Solving the two binding decimal equalities gives (17,66,80)/163.
  for r in [d, d.select([0, 1, 2]).unwrap()] {
    let rows = evaluate(d, r, VRS, refine=true)
    let report = summarize(rows).unwrap()
    for i in [3, 4] {
      let sol = rows[i].unwrap()
      assert_eq(sol.factor, 243.0 / 326.0)
      assert_eq(sol.weights[2], 80.0 / 163.0)
      assert_true(
        radial_refined(d, i, r, VRS, budget=sol.iterations - 1)
        is Err(IterationLimit),
      )
    }
    assert_eq(report.rows[3].rank, report.rows[4].rank)
  }
}

///|
test "subsequent bounds on a mixed edge cannot switch conventions" {
  let v = 3.0 * 0.1
  let d = Dataset::new(
    ["A", "B", "C", "S", "P", "Q"],
    [[4.0, 4.0], [1.0, 4.0], [1.0, 4.0], [3.0, 5.0], [3.0, 5.0], [3.0, 5.0]],
    [
      [0.1, 7.0, 4.0, 5.0],
      [7.0 * 0.1, 1.0, 1.0, 5.0],
      [0.012499999999999999, 7.875, 4.0, 2.0],
      [v, 5.0, 5.0, 1.0],
      [v, 5.0, 4.0, 1.0],
      [v, 5.0, 3.0, 1.0],
    ],
  ).unwrap()
  // On the measured edge AB, y1 and y2 force A:B=2:1. Mixing with
  // the stronger observation S still uses exactly 3 of the first input.
  for refine in [false, true] {
    let rows = evaluate(d, d, VRS, refine~)
    for i in [3, 4, 5] {
      assert_eq(rows[i].unwrap().factor, 1.0)
      assert_eq(rows[i].unwrap().projected_inputs[0], 3.0)
    }
  }
}

///|
test "a slack axis crossing a tick cannot suppress a different supporting edge" {
  let labels = ["A", "B", "C", "P", "Q"]
  let u = 7.0 * 0.1
  let w = 12.0 * 0.1
  let di = Dataset::new(
    labels,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 2.0], [2.0, 2.0]],
    [
      [0.1, 7.0, u],
      [u, 1.0, 0.5],
      [0.012499999999999999, 7.875, 0.21],
      [3.0 * 0.1, 5.0, 0.1],
      [3.0 * 0.1, 5.0, 0.05],
    ],
  ).unwrap()
  let do1 = Dataset::new(
    labels,
    [
      [0.1, 13.0, 0.1, 2.0],
      [0.9000000000000001, 5.0, 3.0 * 0.1, 1.0],
      [w, 2.0, 0.15, 2.0],
      [u, 7.0, 1.5, 4.0],
      [u, 7.0, 1.51, 4.0],
    ],
    [[1.0, 2.0], [1.0, 3.0], [12.0, 2.0], [3.0, 1.0], [3.0, 1.0]],
  ).unwrap()
  let do2 = Dataset::new(
    labels,
    [
      [0.1, 13.0, 0.1, 1.0],
      [0.9000000000000001, 5.0, w, 1.0],
      [w, 2.0, 0.15, 2.0],
      [u, 7.0, 1.4, 3.0],
      [u, 7.0, 2.0, 3.0],
    ],
    [[1.0, 2.0], [1.0, 10.0], [12.0, 2.0], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  // The respective binding mixtures are A:B=2:1, C=2/5 and
  // A:B:C=65:55:56. The third axis is slack for every reference.
  for
    (d, out, expected) in [(di, false, 1.0), (do1, true, 1.8), (do2, true, 4.5)] {
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      for refine in [false, true] {
        let rows = evaluate(d, r, VRS, output=out, refine~)
        let summary = summarize(rows, output=out).unwrap()
        for i in [3, 4] {
          assert_eq(rows[i].unwrap().factor, expected)
        }
        assert_eq(summary.rows[3].rank, summary.rows[4].rank)
      }
    }
  }
}

///|
test "repeated constraints do not provide additional evidence for a mixed unit" {
  let x = [[4.0, 4.0], [2.0, 4.0], [5.0, 7.0], [2.0, 5.0]]
  let y = [
    [0.1, 7.0, 2.0, 2.0],
    [7.0 * 0.1, 1.0, 5.0, 6.0],
    [0.012499999999999999, 7.875, 6.0, 2.0],
    [3.0 * 0.1, 5.0, 3.0, 1.0],
  ]
  for ys in [y, y.map(fn(row) { [..row, row[0]] })] {
    let d = Dataset::new(["A", "B", "C", "T"], x, ys).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    // With weights (17,66,80)/163 the first input is 600/163.
    for refine in [false, true] {
      let sol = evaluate(d, r, VRS, refine~)[3].unwrap()
      assert_eq(sol.factor, 300.0 / 163.0)
      assert_eq(sol.weights[2], 80.0 / 163.0)
      assert_eq(sol.projected_outputs.length(), ys[0].length())
    }
  }
}

///|
test "a proportional reference payoff with extra budget is not a new tradeoff" {
  let y = [
    [0.1, 7.0, 1.0, 4.0],
    [7.0 * 0.1, 1.0, 6.0, 4.0],
    [0.012499999999999999, 7.875, 6.0, 1.0],
    [3.0 * 0.1, 5.0, 1.0, 1.0],
  ]
  for
    x in [
      [[2.0], [1.0], [3.0], [4.0]],
      [[2.0, 2.0], [1.0, 1.0], [3.0, 3.0], [4.0, 8.0]],
      [[6.0, 2.0], [3.0, 1.0], [9.0, 3.0], [24.0, 4.0]],
    ] {
    let d = Dataset::new(["A", "B", "C", "T"], x, y).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    // The first two outputs fix A:B=2:1, consuming (2*2+1)/3.
    for refine in [false, true] {
      let sol = evaluate(d, r, VRS, refine~)[3].unwrap()
      assert_eq(sol.factor, 5.0 / 12.0)
      assert_eq(sol.weights[0], 2.0 / 3.0)
      assert_eq(sol.projected_inputs.length(), x[0].length())
    }
  }
}

///|
test "leaving out an activity cannot improve the original radial optimum" {
  let d = Dataset::new(
    ["A", "B", "C", "P"],
    [[1.0, 2.0], [1.0, 2.0], [3.0, 1.0], [3.0, 2.0]],
    [
      [0.1, 7.0],
      [7.0 * 0.1, 1.0],
      [0.012499999999999999, 7.875],
      [3.0 * 0.1, 5.0],
    ],
  ).unwrap()
  // A reduced optimum is a full-set feasible solution after inserting a zero.
  for r in [d, d.select([2, 0, 3, 1]).unwrap()] {
    let s = sensitivity(d, 3, r, VRS).unwrap()
    assert_eq(s.minimum, s.baseline.factor)
    for e in s.exclusions {
      let p = e.result.unwrap()
      assert_true(p.factor >= s.baseline.factor)
      assert_false(p.reference_names.contains(e.excluded))
    }
  }
}

///|
test "a parallel redundant budget cannot change a two-axis supporting line" {
  let u = 7.0 * 0.1
  let w = 12.0 * 0.1
  for repeated in [false, true] {
    let r = Dataset::new(
      ["A", "B", "C"],
      if repeated {
        [[0.1, 43.0, 43.0], [1.5000000000000002, 1.0, 1.0], [w, 10.0, 10.0]]
      } else {
        [[0.1, 43.0], [1.5000000000000002, 1.0], [w, 10.0]]
      },
      [[1.0, 2.0], [1.0, 3.0], [12.0, 2.0]],
    ).unwrap()
    let d = Dataset::new(
      ["P", "Q"],
      if repeated {
        [[u, 25.0, 25.0], [u, 25.0, 26.0]]
      } else {
        [[u, 25.0], [u, 25.0]]
      },
      [[3.0, 1.0], [3.0, 1.0]],
    ).unwrap()
    // B is just above the measured line. A:C=5:6 gives outputs (7,2).
    for refine in [false, true] {
      let rows = evaluate(d, r, VRS, output=true, refine~)
      for i in [0, 1] {
        assert_eq(rows[i].unwrap().factor, 2.0)
        assert_eq(rows[i].unwrap().weights, [5.0 / 11.0, 0.0, 6.0 / 11.0])
        let s = sensitivity(d, i, r, VRS, output=true).unwrap()
        assert_eq(s.maximum, s.baseline.factor)
      }
    }
  }
}

///|
test "a split supporting plane must also preserve the directional optimum" {
  let u = 7.0 * 0.1
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [
      [0.1, 5.0, 21.0, 1.0, 3.0],
      [0.1, 21.0, 5.0, 1.0, 3.0],
      [0.9000000000000001, 5.0, 5.0, 1.0, 3.0],
      [12.0 * 0.1, 2.0, 2.0, 2.0, 1.0],
    ],
    [[1.0, 2.0], [1.0, 2.0], [1.0, 4.0], [12.0, 2.0]],
  ).unwrap()
  let d = Dataset::new(
    ["P", "Q"],
    [[u, 7.0, 7.0, 1.5, 3.0], [u, 7.0, 7.0, 2.0, 3.0]],
    [[1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  // (7,7,22,8)/44 yields (3,3). The fourth input can fall to 1
  // for either unit when only this input is being reduced.
  for refine in [false, true] {
    let rows = evaluate(d, r, VRS, output=true, refine~)
    let report = summarize(rows, output=true).unwrap()
    for i in [0, 1] {
      assert_eq(rows[i].unwrap().factor, 3.0)
      let distance = directional(d, i, r, VRS, [0.0, 0.0, 0.0, 1.0, 0.0], [
          0.0, 0.0,
        ]).unwrap().distance
      assert_eq(distance, if i == 0 { 1.0 / 3.0 } else { 0.5 })
    }
    assert_eq(report.rows[0].rank, report.rows[1].rank)
  }
}

///|
test "the evaluated activity cannot change a supporting edge by loosening an unrelated coordinate" {
  let ids = ["A", "B", "C", "P", "Q"]
  let u = 7.0 * 0.1
  let v = 3.0 * 0.1
  let di = Dataset::new(
    ids,
    [[1.0, 20.0], [1.0, 20.0], [2.0, 9.0], [2.0, 25.0], [2.0, 25.0]],
    [
      [0.1, 7.0, 3.0],
      [u, 1.0, 3.0],
      [0.012499999999999999, 7.875, 3.0],
      [v, 5.0, 2.0],
      [v, 5.0, 1.0],
    ],
  ).unwrap()
  let dout = Dataset::new(
    ids,
    [
      [0.1, 13.0, 2.0],
      [0.9000000000000001, 5.0, 1.0],
      [12.0 * 0.1, 2.0, 2.0],
      [u, 7.0, 3.0],
      [u, 7.0, 4.0],
    ],
    [[1.0, 1.0], [1.0, 1.0], [12.0, 12.0], [3.0, 2.0], [3.0, 2.0]],
  ).unwrap()
  // The input optimum uses C=80/163. The output optimum uses C=6/11.
  for
    (d, out, expected) in [(di, false, 243.0 / 326.0), (dout, true, 7.0 / 3.0)] {
    for r in [d, d.select([2, 0, 1]).unwrap()] {
      for refine in [false, true] {
        let results = evaluate(d, r, VRS, output=out, refine~)
        let report = summarize(results, output=out).unwrap()
        for i in [3, 4] {
          let gx = Array::make(d.input_count(), if out { 0.0 } else { 1.0 })
          let gy = Array::make(d.output_count(), if out { 1.0 } else { 0.0 })
          assert_eq(results[i].unwrap().factor, expected)
          near(
            directional(d, i, r, VRS, gx, gy).unwrap().distance,
            (expected - 1.0).abs(),
          )
        }
        assert_eq(report.rows[3].rank, report.rows[4].rank)
      }
    }
  }
}

///|
test "a coincident external limit cannot change proportional prices on an edge" {
  let u = 7.0 * 0.1
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [
      [0.1, 13.0, 1.0],
      [0.9000000000000001, 5.0, 1.0],
      [12.0 * 0.1, 2.0, 2.0],
      [u, 7.0, 3.0],
    ],
    [[2.0, 2.0], [2.0, 2.0], [3.0, 3.0], [0.5, 1.0]],
  ).unwrap()
  let d = Dataset::new(["P", "Q"], [[u, 7.0, 3.0], [u, 7.0, 4.0]], [
    [1.0, 1.0],
    [1.0, 1.0],
  ]).unwrap()
  // D is on the target ordinate. The three independent observations
  // have proportional outputs and A:C=5:6 supplies both at 28/11.
  for i in [0, 1] {
    let sol = radial_refined(d, i, r, VRS, output=true).unwrap()
    assert_eq(sol.factor, 28.0 / 11.0)
    assert_eq(sol.weights[3], 0.0)
  }
}

///|
test "equal scalar payoffs must not hide a better directional projection" {
  let u = 7.0 * 0.1
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.1, 13.0, 1.0], [0.9000000000000001, 5.0, 1.0], [12.0 * 0.1, 2.0, 2.0]],
    [[2.0], [2.0], [2.0]],
  ).unwrap()
  let d = Dataset::new(["P", "Q"], [[u, 7.0, 1.5], [u, 7.0, 1.6]], [
    [1.0],
    [1.0],
  ]).unwrap()
  // A:B=1:3 uses exactly one unit of input three, the minimum observed.
  for i in [0, 1] {
    let sol = directional(d, i, r, VRS, [0.0, 0.0, 1.0], [0.0]).unwrap()
    assert_eq(sol.distance, if i == 0 { 1.0 / 3.0 } else { 0.375 })
    assert_eq(sol.projected_inputs[2], 1.0)
    assert_eq(additive(d, i, r, VRS).unwrap().target.projected_inputs[2], 1.0)
    assert_eq(
      radial_refined(d, i, r, VRS, output=true).unwrap().projected_inputs[2],
      1.0,
    )
  }
}

///|
test "an edge unit cannot empty the feasible three-budget section" {
  let d = Dataset::new(["T"], [[7.0 * 0.1, 7.0, 1.8]], [[3.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.1, 13.0, 2.0], [0.9000000000000001, 5.0, 1.0], [12.0 * 0.1, 2.0, 2.0]],
    [[1.0], [1.0], [12.0]],
  ).unwrap()
  // The third budget forces b >= 1/5. From the second, 8b + 11c >= 6;
  // the first gives 8b + 11c <= 6, to the precision of the readings.
  // Hence c <= 2/5 and the maximum output is 1 + 11(2/5) = 5.4.
  for refine in [false, true] {
    let row = evaluate(d, r, VRS, output=true, refine~)[0].unwrap()
    near(row.factor, 1.8)
    for i, weight in [0.4, 0.2, 0.4] {
      near(row.weights[i], weight)
    }
  }
  near(directional(d, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance, 0.8)
  near(additive(d, 0, r, VRS).unwrap().target.projected_outputs[0], 5.4)
}

///|
test "relaxing the second budget cannot invalidate the AB mixture" {
  let u = 7.0 * 0.1
  let d = Dataset::new(
    ["P", "Q"],
    [[u, 6.999999999999999, 1.0], [u, 7.0, 1.0]],
    [[1.0], [1.0]],
  ).unwrap()
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.1, 14.5, 1.0], [1.19, 0.8750000000000001, 1.0], [12.0 * 0.1, 0.75, 2.0]],
    [[2.0], [2.0], [3.0]],
  ).unwrap()
  // x3 forbids C. Every feasible combination of A and B produces 2.
  for refine in [false, true] {
    let rows = evaluate(d, r, VRS, output=true, refine~)
    for row in rows {
      assert_eq(row.unwrap().factor, 2.0)
      assert_eq(row.unwrap().weights[2], 0.0)
    }
    let report = summarize(rows, output=true).unwrap()
    assert_eq(report.rows[0].rank, report.rows[1].rank)
  }
}

///|
test "a demand implied by another output cannot change the pricing edge" {
  let v = 3.0 * 0.1
  let d = Dataset::new(["P", "Q"], [[3.0, 2.0], [3.0, 2.0]], [
    [v, 5.0, 5.0],
    [v, 5.0, 4.0],
  ]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [[1.0, 2.0], [1.0, 2.0], [3.0, 1.0], [1.0, 1.0]],
    [
      [0.1, 7.0, 7.0],
      [7.0 * 0.1, 1.0, 1.0],
      [0.012499999999999999, 7.875, 7.875],
      [0.012499999999999999, 1.0, 7.875],
    ],
  ).unwrap()
  // y3 >= y2 throughout the technology. On the measured AB edge
  // the second input equals 2, so a radial input contraction is impossible.
  for refine in [false, true] {
    let rows = evaluate(d, r, VRS, refine~)
    for row in rows {
      assert_eq(row.unwrap().factor, 1.0)
    }
    let report = summarize(rows).unwrap()
    assert_eq(report.rows[0].rank, report.rows[1].rank)
  }
}

///|
test "changing the origin and units of an implied demand preserves identical scores" {
  let v = 3.0 * 0.1
  for scale in [0.125, 2.0, 10.0] {
    for swap in [false, true] {
      fn outputs(a : Double, b : Double, c : Double) -> Array[Double] {
        let z = scale * c + 0.25
        if swap {
          [a, z, b]
        } else {
          [a, b, z]
        }
      }
      let d = Dataset::new(["P", "Q"], [[3.0, 2.0], [3.0, 2.0]], [
        outputs(v, 5.0, 5.0),
        outputs(v, 5.0, 4.0),
      ]).unwrap()
      let r = Dataset::new(
        ["A", "B", "C", "D"],
        [[1.0, 2.0], [1.0, 2.0], [3.0, 1.0], [1.0, 1.0]],
        [
          outputs(0.1, 7.0, 7.0),
          outputs(7.0 * 0.1, 1.0, 1.0),
          outputs(0.012499999999999999, 7.875, 7.875),
          outputs(0.012499999999999999, 1.0, 7.875),
        ],
      ).unwrap()
      for row in evaluate(d, r, VRS) {
        assert_eq(row.unwrap().factor, 1.0)
      }
    }
  }
}

///|
test "a tighter cut without competing prices cannot improve the optimum" {
  let v = 3.0 * 0.1
  let d = Dataset::new(["P", "Q", "R"], [[1.0, 1.0], [1.0, 1.0], [1.0, 1.0]], [
    [v, 5.0, 4.0, 2.0],
    [v, 5.0, 3.75, 2.0],
    [v, 5.0, 3.0, 2.0],
  ]).unwrap()
  let r = Dataset::new(["A", "B", "C"], [[3.0, 1.0], [2.0, 3.0], [4.0, 2.0]], [
    [0.1, 7.0, 5.0, 2.0],
    [7.0 * 0.1, 1.0, 2.0, 4.0],
    [0.012499999999999999, 7.875, 5.0, 3.0],
  ]).unwrap()
  // For literal readings y3 >= 4 forces b <= 1/3. Even with c=0,
  // y1 <= (0.2 + 0.7000000000000001)/3 < 0.30000000000000004.
  // Solving the first two binding inequalities gives (17,66,80)/163
  // at the least possible c. That mixture produces y3=617/163.
  for refine in [false, true] {
    let rows = evaluate(d, r, VRS, refine~)
    assert_true(rows[0] is Err(Infeasible))
    for i in [1, 2] {
      let row = rows[i].unwrap()
      assert_eq(row.factor, 503.0 / 163.0)
      assert_eq(row.weights, [17.0 / 163.0, 66.0 / 163.0, 80.0 / 163.0])
    }
  }
}

///|
test "a fractional reference mixture survives a relaxation onto a product tick" {
  let a = [0.8999999999999999, 3.0]
  let b = [29.0 * 0.1, 1.0]
  let c = [0.1, 100.0]
  let d = Dataset::new(
    ["A", "B", "C", "T", "U"],
    [a, b, c, [1.9, 2.0], [19.0 * 0.1, 2.0]],
    [[2.0], [2.0], [0.5], [1.0], [1.0]],
  ).unwrap()
  let ext = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [0.5]]).unwrap()
  // Half A and half B attain the largest observed output under both
  // input limits; the only tightening of the second bound is equality.
  for r in [d, ext] {
    for i in [3, 4] {
      assert_eq(output_radial(d, i, r, VRS).unwrap().factor, 2.0)
      assert_eq(radial_refined(d, i, r, VRS, output=true).unwrap().factor, 2.0)
      assert_eq(
        directional(d, i, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      near(additive(d, i, r, VRS).unwrap().normalized_gain, 1.0)
    }
  }
  let rows = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows
  assert_eq(rows[3].rank, rows[4].rank)
}

///|
test "the opposite side of a partial evaluation grid cannot price the reference" {
  let a = [0.2, 10.0]
  let b = [6.0 * 0.1, 1.0]
  let t = [0.4, 5.500000000000001]
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  // A share of 0.50000000000000012 gives y2 = 5.50000000000000108
  // and y1 > 0.4. Every reference mixture has unit cost.
  for k in [2.0, 4.0] {
    let d = Dataset::new(["T", "B", "C", "D"], [[k], [1.0], [3.0], [3.0]], [
      t,
      b,
      [0.1, 12.0],
      [0.15, 3.0],
    ]).unwrap()
    assert_eq(radial_refined(d, 0, r, VRS).unwrap().factor, 1.0 / k)
    near(
      directional(d, 0, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
      1.0 - 1.0 / k,
    )
  }
  let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [a, b, t]).unwrap()
  let extended = Dataset::new(
    ["A", "B", "T", "D"],
    [[1.0], [1.0], [2.0], [3.0]],
    [a, b, t, [0.1, 1.0]],
  ).unwrap()
  for data in [d, extended] {
    assert_eq(radial_refined(data, 2, data, VRS).unwrap().factor, 0.5)
    near(additive(data, 2, data, VRS).unwrap().normalized_gain, 0.5)
    assert_eq(
      directional(data, 2, data, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
}

///|
test "exact proportional copies preserve both unit evidence and constraint dimensions" {
  for scale in [0.5, 2.0, 8.0] {
    for swap in [true, false] {
      fn axes(v : Double, h : Double) -> Array[Double] {
        if swap {
          [v * scale, h, v]
        } else {
          [v, h, v * scale]
        }
      }
      let d = Dataset::new(
        ["T", "A", "B"],
        [axes(0.9, 2.0), axes(0.1, 3.0), axes(17.0 * 0.1, 1.0)],
        [[1.0], [2.0], [2.0]],
      ).unwrap()
      let s = radial_refined(d, 0, d, VRS, output=true).unwrap()
      assert_eq(s.factor, 2.0)
      assert_eq(s.weights, [0.0, 0.5, 0.5])
      assert_eq(additive(d, 0, d, VRS).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(d, 0, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      assert_eq(
        directional(d, 0, d, VRS, [1.0, 0.0, 0.0], [0.0]).unwrap().distance,
        0.0,
      )
    }
  }
}

///|
test "a complete primitive grid does not need a dominated unit marker" {
  let v = 3.0 * 0.1
  let d = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
    [v, 2.0],
    [0.2, 3.0],
    [0.4, 1.0],
  ]).unwrap()
  let extra = Dataset::new(["T", "A", "B", "C"], [[2.0], [1.0], [1.0], [2.0]], [
    [v, 2.0],
    [0.2, 3.0],
    [0.4, 1.0],
    [0.1, 1.0],
  ]).unwrap()
  for data in [d, extra] {
    let row = radial_refined(data, 0, data, VRS).unwrap()
    assert_eq(row.factor, 0.5)
    assert_eq(row.weights[1], 0.5)
    assert_eq(row.weights[2], 0.5)
    assert_eq(additive(data, 0, data, VRS).unwrap().normalized_gain, 0.5)
  }
  let t = Dataset::new(["below", "mid"], [[v, 1.9999999999999998], [v, 2.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  let r = Dataset::new(["A", "B"], [[0.2, 3.0], [0.4, 1.0]], [[2.0], [2.0]]).unwrap()
  let more = Dataset::new(
    ["A", "B", "C"],
    [[0.2, 3.0], [0.4, 1.0], [0.1, 5.0]],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  // In tenths x1 <= 3 forces b <= (1+c)/2 so x2 >= 2+c.
  for refs in [r, more] {
    assert_true(output_radial(t, 0, refs, VRS) is Err(Infeasible))
    assert_eq(output_radial(t, 1, refs, VRS).unwrap().factor, 2.0)
  }
}

///|
test "a larger tick on a copied axis cannot become its unit by accident" {
  // A and B have equal unit cost and their decimal midpoint has y2=2
  // and y1=6.500000000000001e-7. Dividing each exact Double by two
  // makes a different observation spell the old unit, and round-trip
  // strings in the new units need not have the same number of digits.
  for swap in [true, false] {
    fn outputs(y : Double, z : Double) -> Array[Double] {
      if swap {
        [y / 2.0, z, y]
      } else {
        [y, z, y / 2.0]
      }
    }
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [
      outputs(2.0e-8, 3.0),
      outputs(1.2800000000000002e-6, 1.0),
      outputs(1.0e-8, 0.01),
    ]).unwrap()
    let d = Dataset::new(["mid", "above"], [[2.0], [2.0]], [
      outputs(6.500000000000001e-7, 2.0),
      outputs(6.500000000000002e-7, 2.0),
    ]).unwrap()
    let subunit = Dataset::new(
      ["A", "B", "C", "D"],
      [[1.0], [1.0], [3.0], [4.0]],
      [
        outputs(2.0e-8, 3.0),
        outputs(1.2800000000000002e-6, 1.0),
        outputs(1.0e-8, 0.01),
        outputs(5.0e-9, 0.005),
      ],
    ).unwrap()
    for panel in [r, subunit] {
      assert_eq(radial_refined(d, 0, panel, VRS).unwrap().factor, 0.5)
      assert_true(radial_refined(d, 1, panel, VRS) is Err(Infeasible))
    }
  }
}

///|
test "the same frontier interval supports adjacent input allowances" {
  // On the unmarked tenths scale, 0.7 B in the first case and 0.5 B
  // in the second attain both bounds. Relaxing x1 cannot exclude them.
  for
    (b, target, up, cost, limit, weight) in [
      (12.0 * 0.1, 0.9, 0.9000000000000001, 11.0, 4.0, 0.7),
      (48.0 * 0.1, 2.5, 2.5000000000000004, 3.0, 2.0, 0.5),
    ] {
    let d = Dataset::new(["T", "U"], [[target, limit], [up, limit]], [
      [1.0],
      [1.0],
    ]).unwrap()
    let r = Dataset::new(["A", "B"], [[0.2, cost], [b, 1.0]], [[2.0], [2.0]]).unwrap()
    for i in 0..<2 {
      let z = radial_refined(d, i, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[1], weight)
    }
  }
}

///|
test "unmarked frontiers survive dominated rows and exact copies" {
  for
    (a, b, target) in [
      (0.2, 6.0 * 0.1, 0.4),
      (0.2, 34.0 * 0.1, 1.8),
      (3.0 * 0.1, 0.5, 0.4),
      (0.2, 48.0 * 0.1, 2.5),
    ] {
    for copy in [true, false] {
      fn pair(x : Double, y : Double) -> Array[Double] {
        if copy {
          [x, y, x / 2.0]
        } else {
          [x, y]
        }
      }
      let x = [pair(a, 3.0), pair(b, 1.0)]
      let y = [[2.0], [2.0]]
      let names = ["A", "B"]
      let t = pair(target, 2.0)
      let d = Dataset::new(["T"], [t], [[1.0]]).unwrap()
      for extra in [0.0, 0.5, 0.25] {
        if extra > 0.0 {
          x.push(pair(extra, 4.0))
          y.push([1.0])
          names.push(extra.to_string())
        }
        let r = Dataset::new(names, x, y).unwrap()
        let ids = names.copy()
        let xs = x.copy()
        let ys = y.copy()
        ids.push("T")
        xs.push(t)
        ys.push([1.0])
        let p = Dataset::new(ids, xs, ys).unwrap()
        for
          sol in [
            output_radial(d, 0, r, VRS),
            output_radial(p, names.length(), p, VRS),
          ] {
          let z = sol.unwrap()
          assert_eq(z.factor, 2.0)
          assert_eq(z.weights[0], 0.5)
          assert_eq(z.weights[1], 0.5)
        }
      }
    }
  }
}

///|
test "a competing adjacent marker has the same vote on and off a tick" {
  let d = Dataset::new(
    ["A", "B", "C", "D", "T", "U"],
    [
      [0.000009999999999999999, 3.0],
      [0.00033000000000000005, 1.0],
      [0.00001, 100.0],
      [0.00033, 0.9999999999999999],
      [0.00016999999999999999, 2.0],
      [0.00017, 2.0],
    ],
    [[2.0], [2.0], [0.5], [0.5], [1.0], [1.0]],
  ).unwrap()
  // A disqualifies the inactive unit at C. Keeping all four decimal
  // readings gives T its own projection and U an A/B/D combination.
  for refine in [true, false] {
    let rows = evaluate(d, d, VRS, output=true, refine~)
    assert_eq(rows[4].unwrap().factor, 1.0)
    near(rows[5].unwrap().factor, 127.0 / 88.0)
  }
}

///|
test "exact column permutations preserve both radial orientations" {
  let u = 3.0 * 0.1
  for
    (a, b, t, input) in [
      (
        [0.1, 0.2, 0.5, 3.0],
        [u, 2.0 * u, 1.5000000000000002, 1.0],
        [0.2, 0.4, 1.0, 2.0],
        true,
      ),
      (
        [0.1, 0.2, 1.0, 3.0],
        [u, 2.0 * u, 3.0000000000000004, 1.0],
        [0.2, 0.4, 2.0, 2.0],
        true,
      ),
      (
        [0.1, 0.0125, 1.0, 3.0],
        [0.5, 0.0625, 5.0, 1.0],
        [u, u / 8.0, 3.0000000000000004, 2.0],
        false,
      ),
    ] {
    for p in [[0, 1, 2, 3], [2, 1, 0, 3], [1, 2, 0, 3], [3, 0, 2, 1]] {
      let x = [a, b, t].map(fn(row) { p.map(fn(j) { row[j] }) })
      let names = ["A", "B", "T"]
      let d = (if input {
        Dataset::new(names, x, [[2.0], [2.0], [1.0]])
      } else {
        Dataset::new(names, [[1.0], [1.0], [2.0]], x)
      }).unwrap()
      let z = radial_refined(d, 2, d, VRS, output=input).unwrap()
      assert_eq(z.factor, if input { 2.0 } else { 0.5 })
      assert_eq(z.weights, [0.5, 0.5, 0.0])
      assert_false(strongly_efficient(d, 2, z).unwrap())
    }
  }
}

///|
test "inactive multiples cannot discard a feasible decimal mixture" {
  let a = [0.2, 10.0]
  let b = [6.0 * 0.1, 1.0]
  let t = [0.4, 5.500000000000001]
  let d = Dataset::new(["T"], [[2.0]], [t]).unwrap()
  for i in 1..<7 {
    let c = [i.to_double() * 0.1, 1.0]
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [a, b, c]).unwrap()
    let p = Dataset::new(["A", "B", "T", "C"], [[1.0], [1.0], [2.0], [3.0]], [
      a, b, t, c,
    ]).unwrap()
    for sol in [radial_refined(d, 0, r, VRS), radial_refined(p, 2, p, VRS)] {
      let z = sol.unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[0], 0.5000000000000001)
      assert_eq(z.weights[z.weights.length() - 1], 0.0)
    }
  }
}

///|
test "a finer tick on an exact scaled copy cannot override a literal marker" {
  // Both decimal midpoints exceed the first input bound. The marker
  // cannot replace either peer at x2 <= 2 without breaking x1.
  for
    (a, b, u, t, scale) in [
      (
        0.019000000000000003, 0.08900000000000001, 0.001, 0.054000000000000006, 0.25,
      ),
      (
        3.4000000000000003e-7, 4.6000000000000004e-7, 1.0e-8, 4.0000000000000003e-7,
        0.25,
      ),
    ] {
    for copy in [true, false] {
      fn pair(x : Double, y : Double) -> Array[Double] {
        if copy {
          [x * scale, x, y]
        } else {
          [x, y]
        }
      }
      let d = Dataset::new(["T"], [pair(t, 2.0)], [[1.0]]).unwrap()
      let r = Dataset::new(
        ["A", "B", "C"],
        [pair(a, 3.0), pair(b, 1.0), pair(u, 100.0)],
        [[2.0], [2.0], [1.0]],
      ).unwrap()
      assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
    }
  }
}

///|
test "an inferior fractional observation cannot erase primitive spacing" {
  // Two and four tenths bracket three tenths. Each additional output
  // is dominated by B; neither its price nor its digits can help.
  for extra in [0.15, 0.25, 0.35000000000000003] {
    let y = [[0.2, 3.0], [0.4, 1.0], [extra, 0.5]]
    let t = [3.0 * 0.1, 2.0]
    let d = Dataset::new(["T"], [[2.0]], [t]).unwrap()
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], y).unwrap()
    y.push(t)
    let p = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [3.0], [2.0]], y).unwrap()
    for sol in [radial_refined(d, 0, r, VRS), radial_refined(p, 3, p, VRS)] {
      let z = sol.unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
    }
    assert_eq(additive(d, 0, r, VRS).unwrap().normalized_gain, 0.5)
  }
}

///|
test "adding dominated history preserves improvement after a CSV and JSON round trip" {
  let csv = "unit,input:x,output:y,output:z\nT,2,0.30000000000000004,2\nA,1,0.2,3\nB,1,0.4,1"
  let tab = read_csv(csv).unwrap()
  let d = read_json(tab.to_json().stringify()).unwrap().dataset()
  let old = read_csv("unit,input:x,output:y,output:z\nC,3,0.15,1")
    .unwrap()
    .dataset()
  let periods = [old, d]
  for width in [1, 2] {
    let w = rolling_windows(periods, width, VRS).unwrap()[1]
    let r = pool_periods(periods, 2 - width, 2).unwrap()
    let t = w.results[0].unwrap()
    assert_eq(t.factor, 0.5)
    assert_false(strongly_efficient(d, 0, t).unwrap())
    let last = summarize(w.results).unwrap().rows[2]
    assert_eq(last.unit, "T")
    assert_eq(last.rank, 3)
    assert_eq(additive(d, 0, r, VRS).unwrap().normalized_gain, 0.5)
    assert_eq(
      directional(d, 0, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
}

///|
test "changing units of a duplicate input cannot eliminate an external midpoint" {
  // B's weight must be at least 1/2 by the second input, and at
  // most 1/2 by the first. Both peers attain the output bound of 2.
  for
    (a, b, t, scale) in [
      (3.0 * 0.1, 0.5, 0.4, 0.25),
      (13.0 * 0.0001, 0.0015, 0.0014, 0.5),
      (0.05, 3.0 * 0.05, 0.1, 4.0),
      (3.2e-7, 6.800000000000001e-7, 5.0e-7, 0.03125),
    ] {
    let x = [[a, 3.0], [b, 1.0], [t, 2.0]]
    for rows in [x, x.map(fn(row) { [row[0] * scale, row[1], row[0]] })] {
      let d = Dataset::new(["A", "B", "T"], rows, [[2.0], [2.0], [1.0]]).unwrap()
      let z = radial_refined(d, 2, d, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights, [0.5, 0.5, 0.0])
      assert_false(strongly_efficient(d, 2, z).unwrap())
      let batch = evaluate(d, d, VRS, output=true)
      let item = summarize(batch, output=true).unwrap().rows[2]
      assert_eq(item.unit, "T")
      assert_eq(item.score, 0.5)
      assert_eq(item.rank, 3)
      assert_eq(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
      assert_eq(sensitivity(d, 2, d, VRS, output=true).unwrap().failed, 0)
    }
  }
}

///|
test "the exact decimal midpoint survives a halved output with no other unit marker" {
  let y = [
    [2.0e-8, 3.0],
    [1.2800000000000002e-6, 1.0],
    [6.500000000000001e-7, 2.0],
  ]
  for rows in [y, y.map(fn(row) { [row[0], row[1], row[0] / 2.0] })] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], rows).unwrap()
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [rows[0], rows[1]]).unwrap()
    for p in [r, d] {
      let z = radial_refined(d, 2, p, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(additive(d, 2, p, VRS).unwrap().normalized_gain, 0.5)
      let gy = Array::make(rows[0].length(), 0.0)
      assert_eq(directional(d, 2, p, VRS, [1.0], gy).unwrap().distance, 0.5)
    }
  }
}

///|
test "a secondary fine grid cannot close a genuine gap at an observed unit" {
  for
    (b, limit, scale) in [
      (0.027000000000000003, 0.014, 0.25),
      (0.009000000000000003, 0.005000000000000001, 16.0),
    ] {
    for copy in [true, false] {
      fn pair(x : Double, v : Double) -> Array[Double] {
        if copy {
          [x, v, x * scale]
        } else {
          [x, v]
        }
      }
      let d = Dataset::new(["T"], [pair(limit, 2.0)], [[1.0]]).unwrap()
      let p = Dataset::new(
        ["A", "B", "C"],
        [pair(0.001, 3.0), pair(b, 1.0), pair(0.001, 100.0)],
        [[2.0], [2.0], [1.0]],
      ).unwrap()
      assert_true(output_radial(d, 0, p, VRS) is Err(Infeasible))
    }
  }
}

///|
test "an inactive outsider cannot change the units of a two-point interval" {
  for
    (a, b, t, scale) in [
      (0.05, 3.0 * 0.05, 0.1, 4.0),
      (3.2e-7, 6.800000000000001e-7, 5.0e-7, 0.03125),
    ] {
    for copy in [false, true] {
      fn pair(v : Double, cost : Double) -> Array[Double] {
        if copy {
          [v, cost, v * scale]
        } else {
          [v, cost]
        }
      }
      let r = Dataset::new(
        ["A", "B", "extra"],
        [pair(a, 3.0), pair(b, 1.0), pair(1.5 * a, 8.0)],
        [[2.0], [2.0], [0.5]],
      ).unwrap()
      let d = Dataset::new(["T"], [pair(t, 2.0)], [[1.0]]).unwrap()
      let z = radial_refined(d, 0, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights, [0.5, 0.5, 0.0])
    }
  }
}

///|
test "a scaled duplicate and a dominated output together cannot block contraction" {
  for scale in [0.125, 0.25] {
    let y = [[3.5, 3.0], [61.0 * 0.1, 1.0], [48.0 * 0.1, 2.0], [3.45, 0.25]]
    let p = Dataset::new(
      ["A", "B", "T", "D"],
      [[1.0], [1.0], [2.0], [3.0]],
      y.map(fn(r) { [r[0] * scale, r[1], r[0]] }),
    ).unwrap()
    let z = radial_refined(p, 2, p, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights, [0.5, 0.5, 0.0, 0.0])
    assert_false(strongly_efficient(p, 2, z).unwrap())
  }
}

///|
test "lowering a product demand cannot lose a feasible fractional output" {
  for
    (a, b, count) in [
      (4.9999999999999996e-5, 0.0008900000000000001, 47.0),
      (0.00026, 0.0005200000000000001, 39.0),
    ] {
    let r = Dataset::new(["A", "B", "marker"], [[1.0], [1.0], [3.0]], [
      [a, 3.0],
      [b, 1.0],
      [1.0e-5, 0.01],
    ]).unwrap()
    let product = count * 1.0e-5
    let decimal = count / 100000.0
    assert_true(decimal < product)
    for target in [decimal, product] {
      let d = Dataset::new(["T"], [[2.0]], [[target, 2.0]]).unwrap()
      let z = radial_refined(d, 0, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
    }
  }
}

///|
test "an adjacent lower observation is distinct from the marker even after scaling" {
  for
    (u, b, t, scale) in [
      (0.0001, 0.0026999999999999997, 0.0014, 0.125),
      (0.00001, 0.00067, 0.00034, 0.25),
    ] {
    let a = (u.reinterpret_as_int64() - 1L).reinterpret_as_double()
    let lower = (t.reinterpret_as_int64() - 1L).reinterpret_as_double()
    for copy in [true, false] {
      fn pair(v : Double, y : Double) -> Array[Double] {
        if copy {
          [v, y, v * scale]
        } else {
          [v, y]
        }
      }
      let r = Dataset::new(["A", "B", "marker"], [[1.0], [1.0], [3.0]], [
        pair(a, 3.0),
        pair(b, 1.0),
        pair(u, 0.01),
      ]).unwrap()
      let d = Dataset::new(["T", "lower"], [[2.0], [2.0]], [
        pair(t, 2.0),
        pair(lower, 2.0),
      ]).unwrap()
      assert_true(input_radial(d, 0, r, VRS) is Err(Infeasible))
      assert_eq(input_radial(d, 1, r, VRS).unwrap().factor, 0.5)
    }
  }
}

///|
test "a looser budget on a scaled input cannot erase the original frontier" {
  let a = [0.15000000000000002, 3.0, 3.0 * 0.1]
  let b = [0.25, 1.0, 0.5]
  let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  for h in [0.4, 0.6] {
    let d = Dataset::new(["T", "A", "B"], [[0.2, 2.0, h], a, b], [
      [1.0],
      [2.0],
      [2.0],
    ]).unwrap()
    for p in [r, d] {
      let z = radial_refined(d, 0, p, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_false(strongly_efficient(d, 0, z).unwrap())
      assert_eq(
        directional(d, 0, p, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "relaxing a proportional output preserves the unchanged demand in its own units" {
  for
    (a, b, t, scale, loose) in [
      (0.2, 0.4, 3.0 * 0.1, 0.5, 0.2),
      (1.8, 6.4, 41.0 * 0.1, 16.0, 2.05),
      (3.5, 61.0 * 0.1, 48.0 * 0.1, 0.125, 2.4),
    ] {
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
      [a, 3.0, a * scale],
      [b, 1.0, b * scale],
    ]).unwrap()
    let d = Dataset::new(["tight", "loose"], [[2.0], [2.0]], [
      [t, 2.0, t * scale],
      [loose, 2.0, t * scale],
    ]).unwrap()
    let results = evaluate(d, r, VRS, refine=true)
    for i in 0..<2 {
      let z = results[i].unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights, [0.5, 0.5])
      assert_eq(
        directional(d, i, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
        0.5,
      )
      assert_true(additive(d, i, r, VRS).unwrap().normalized_gain >= 0.5)
    }
  }
}

///|
test "an interior tick cannot displace the bracketing product in a larger window" {
  let d = Dataset::new(
    ["T", "A", "B"],
    [[0.8, 2.0], [0.4, 3.0], [12.0 * 0.1, 1.0]],
    [[1.0], [2.0], [2.0]],
  ).unwrap()
  // The historical point costs (1, 2.5). A:B = 1:1 costs (0.8, 2)
  // for identical output; the historical weight must be zero.
  let old = Dataset::new(["C"], [[1.0, 2.5]], [[2.0]]).unwrap()
  for width in [1, 2] {
    let w = rolling_windows([old, d], width, VRS, output=true).unwrap()[1]
    let z = w.results[0].unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights[width], 0.5)
    assert_eq(z.weights[width + 1], 0.5)
    if width == 2 {
      assert_eq(z.weights[0], 0.0)
    }
  }
}

///|
test "a halved decimal output retains its midpoint despite a fractional bystander" {
  let values = [
    [0.02, 3.0],
    [1.2800000000000002, 1.0],
    [0.03, 0.5],
    [0.6500000000000001, 2.0],
  ]
  for y in [values, values.map(fn(r) { [r[0], r[1], r[0] / 2.0] })] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [3.0], [2.0]], y).unwrap()
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [
      y[0],
      y[1],
      y[2],
    ]).unwrap()
    for p in [r, d] {
      let z = radial_refined(d, 3, p, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
    }
  }
}

///|
test "an adjacent demand alone cannot establish an unmarked half tick" {
  // Both constraints force B's share to be exactly 1/2 at the midpoint.
  // The successor of 0.00045 also equals 9 * 0.00005, but neither peer
  // provides evidence for that finer unit. Other queries must not vote.
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [0.0004, 3.0],
    [0.0005, 1.0],
  ]).unwrap()
  let d = Dataset::new(["T", "U", "V", "W", "exact"], Array::make(5, [2.0]), [
    [0.00045000000000000004, 2.0],
    [0.0001, 3.0],
    [6.0 * 0.0001, 2.0],
    [14.0 * 0.0001, 1.0],
    [0.00045, 2.0],
  ]).unwrap()
  for mode in [VRS, NIRS] {
    assert_true(
      input_radial(d.select([0]).unwrap(), 0, r, mode) is Err(Infeasible),
    )
    let results = evaluate(d, r, mode, refine=true)
    assert_true(results[0] is Err(Infeasible))
    assert_eq(results[4].unwrap().factor, 0.5)
  }
  let marked = Dataset::new(["C", "D"], [[1.0], [1.0]], [[0.1, 3.0], [0.2, 1.0]]).unwrap()
  let t = Dataset::new(["T"], [[2.0]], [[3.0 * 0.05, 2.0]]).unwrap()
  assert_eq(input_radial(t, 0, marked, VRS).unwrap().factor, 0.5)
}

///|
test "an exact or slack output copy cannot turn the adjacent demand into a midpoint" {
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [0.0004, 3.0, 0.0008],
    [0.0005, 1.0, 0.001],
  ]).unwrap()
  let next = 0.00045000000000000004
  for mode in [VRS, NIRS] {
    for copy in [next * 2.0, 0.0001] {
      let d = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
        [next, 2.0, copy],
        [0.0004, 3.0, 0.0008],
        [0.0005, 1.0, 0.001],
      ]).unwrap()
      assert_true(input_radial(d, 0, r, mode) is Err(Infeasible))
      assert_eq(input_radial(d, 0, d, mode).unwrap().factor, 1.0)
    }
  }
}

///|
test "a relaxed limit keeps the evidence for a fractional product interval" {
  let b = 14.0 * 0.1
  let r = Dataset::new(["A", "B"], [[1.2, 3.0, 0.3], [b, 1.0, b / 4.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let d = Dataset::new(["T", "U"], [[1.3, 2.0, 0.325], [1.3, 2.0, 0.65]], [
    [1.0],
    [1.0],
  ]).unwrap()
  for z in evaluate(d, r, VRS, output=true, refine=true) {
    assert_eq(z.unwrap().factor, 2.0)
    assert_eq(z.unwrap().weights, [0.5, 0.5])
  }
}

///|
test "a dominated nonproportional observation cannot break a decimal output ratio" {
  let b = 4.200000000000001
  let t = (2.0 + b) / 2.0
  let d = Dataset::new(["A", "B", "T", "C"], [[1.0], [1.0], [2.0], [3.0]], [
    [2.0, 3.0, 1.0],
    [b, 1.0, b / 2.0],
    [t, 2.0, t / 2.0],
    [1.0, 0.5, 0.25],
  ]).unwrap()
  let loose = Dataset::new(["U"], [[2.0]], [[2.0, 2.0, t / 2.0]]).unwrap()
  for r in [d.select([0, 1]).unwrap(), d, d.select([0, 1, 3]).unwrap()] {
    let z = radial_refined(d, 2, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_false(strongly_efficient(d, 2, z).unwrap())
    assert_eq(input_radial(loose, 0, r, VRS).unwrap().factor, 0.5)
  }
}

///|
test "a fractional peer does not erase the remaining half-unit bracket" {
  let d = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
    [3.0 * 0.05, 2.0],
    [0.1, 3.0],
    [0.2, 1.0],
  ]).unwrap()
  let old = Dataset::new(["C"], [[1.0]], [[0.14, 1.5]]).unwrap()
  for width in [1, 2] {
    let z = rolling_windows([old, d], width, VRS).unwrap()[1].results[0].unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights[z.weights.length() - 1], 0.5)
    assert_eq(z.weights[z.weights.length() - 2], 0.5)
  }
}

///|
test "wasting inputs on another branch cannot make an unchanged branch efficient" {
  for h in [0.4, 0.6] {
    let d = Dataset::new(
      ["T", "R", "A", "B", "C"],
      [
        [0.2, 2.0, 0.4],
        [0.2, 2.0, h],
        [3.0 * 0.05, 3.0, 3.0 * 0.1],
        [0.25, 1.0, 0.5],
        [0.22, 2.5, 0.44],
      ],
      [[1.0], [1.0], [2.0], [2.0], [2.0]],
    ).unwrap()
    let r = d.select([2, 3, 4]).unwrap()
    assert_eq(output_radial(d, 1, r, VRS).unwrap().factor, 2.0)
    let z = radial_refined(d, 0, d, VRS, output=true).unwrap()
    assert_eq(z.factor, 2.0)
    assert_false(strongly_efficient(d, 0, z).unwrap())
    assert_eq(
      directional(d, 0, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    assert_eq(additive(d, 0, d, VRS).unwrap().normalized_gain, 1.0)
  }
}

///|
test "a frontier marker distinguishes an adjacent literal from the product tick" {
  let r = Dataset::new(["A", "B"], [[0.1, 6.0], [6.0 * 0.1, 1.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let d = Dataset::new(["next below", "tick"], [[0.3, 4.0], [3.0 * 0.1, 4.0]], [
    [1.0],
    [1.0],
  ]).unwrap()
  for mode in [VRS, NDRS] {
    let results = evaluate(d, r, mode, output=true, refine=true)
    assert_true(results[0] is Err(Infeasible))
    let z = results[1].unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights, [0.6, 0.4])
  }
}

///|
test "binary changes of scale keep explicit unit evidence at a strict budget" {
  for
    (a, b, u, t, factor) in [
      (2.0999999999999994e-6, 6.5e-6, 1.0e-7, 4.2999999999999995e-6, 0.25),
      (0.0012000000000000003, 0.0022, 0.0001, 0.0017000000000000001, 0.125),
      (0.001, 0.07100000000000001, 0.001, 0.036, 8.0),
    ] {
    for copy in [false, true] {
      fn row(v : Double, h : Double) -> Array[Double] {
        if copy {
          [v * factor, h, v]
        } else {
          [v, h]
        }
      }
      let r = Dataset::new(
        ["A", "B", "unit"],
        [row(a, 3.0), row(b, 1.0), row(u, 100.0)],
        [[2.0], [2.0], [1.0]],
      ).unwrap()
      let looser = (t.reinterpret_as_int64() + 1L).reinterpret_as_double()
      let d = Dataset::new(["T", "U"], [row(t, 2.0), row(looser, 2.0)], [
        [1.0],
        [1.0],
      ]).unwrap()
      assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
      assert_eq(output_radial(d, 1, r, VRS).unwrap().factor, 2.0)
    }
  }
}

///|
test "mixed conversion rebuilds the frontier on a single full row index" {
  // The conversion makes the second readings identical. B was a tradeoff
  // in the source, but is dominated in the visible reference technology.
  let source = Dataset::new(["A", "B"], [[9.0, 1.8], [11.0, 2.8 - 1.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let r = source.rescale([1.0, 10.0], [1.0]).unwrap()
  let d = Dataset::new(["T"], [[10.0, 19.0]], [[1.0]]).unwrap()
  assert_eq(r.inputs(), [[9.0, 18.0], [11.0, 18.0]])
  let plain = Dataset::new(r.names(), r.inputs(), r.outputs()).unwrap()
  for peers in [r, plain, r.select([0, 1]).unwrap()] {
    let z = output_radial(d, 0, peers, VRS).unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights, [1.0, 0.0])
    assert_eq(z.projected_inputs, [9.0, 18.0])
    assert_eq(
      benchmark_report(d, peers, VRS, output=true).unwrap().stringify(),
      benchmark_report(d, plain, VRS, output=true).unwrap().stringify(),
    )
  }
  let reverse = r.select([1, 0]).unwrap()
  assert_eq(output_radial(d, 0, reverse, VRS).unwrap().weights, [0.0, 1.0])
}

///|
test "independent decimal and integer conversions preserve the binding budget" {
  for
    (a, b, t, u) in [
      (
        [0.2, 3.0, 0.02],
        [0.6000000000000001, 1.0, 0.06000000000000001],
        [0.4, 2.0, 0.04],
        [0.8, 2.0, 0.04],
      ),
      (
        [0.12, 3.0, 3.0 * 0.12],
        [0.14, 1.0, 3.0 * 0.14],
        [0.13, 2.0, 0.39],
        [0.13000000000000003, 2.0, 0.39],
      ),
      (
        [0.12, 3.0, 1.5 * 0.12],
        [0.14, 1.0, 1.5 * 0.14],
        [0.13, 2.0, 1.5 * 0.13],
        [0.13000000000000003, 2.0, 1.5 * 0.13],
      ),
      (
        [0.1, 3.0, 0.25],
        [3.0 * 0.1, 1.0, 3.0 * 0.1 * 2.5],
        [0.2, 2.0, 0.5],
        [0.4, 2.0, 0.5],
      ),
      (
        [3.0 * 0.1, 3.0, 3.0 * 0.1 * 1.5],
        [0.9, 1.0, 1.35],
        [0.6, 2.0, 0.6 * 1.5],
        [0.6, 2.0, 0.9],
      ),
      (
        [3.0 * 0.05, 3.0, 3.0 * 0.05 * 10.0],
        [0.75, 1.0, 7.5],
        [0.45, 2.0, 4.5],
        [0.9, 2.0, 4.5],
      ),
      (
        [4.3, 3.0, 0.43],
        [53.0 * 0.1, 1.0, 0.5300000000000001],
        [4.8, 2.0, 0.48],
        [4.8, 2.0, 0.48000000000000004],
      ),
      (
        [9.0 * 0.001, 3.0, 9.0 * 0.001 * 3.0],
        [0.011, 1.0, 0.033],
        [0.01, 2.0, 0.03],
        [0.02, 2.0, 0.03],
      ),
      (
        [0.4, 3.0, 0.12],
        [24.0 * 0.1, 1.0, 24.0 * 0.1 * 0.3],
        [1.4, 2.0, 0.42],
        [2.8, 2.0, 0.42],
      ),
      (
        [21.0 * 0.0001, 3.0, 21.0 * 0.0001 * 0.4],
        [0.0027, 1.0, 0.0027 * 0.4],
        [0.0024, 2.0, 0.0024 * 0.4],
        [0.0024, 2.0, 0.00096],
      ),
      (
        [0.1, 3.0, 0.01],
        [0.36, 1.0, 0.036],
        [0.23, 2.0, 0.023],
        [0.46, 2.0, 0.023],
      ),
      (
        [0.019, 5.0, 0.0133],
        [71.0 * 0.001, 1.0, 0.0497],
        [0.058, 2.0, 0.0406],
        [0.116, 2.0, 0.0406],
      ),
      (
        [0.03, 3.0, 0.03 * (1.0 / 3.0)],
        [0.27, 1.0, 0.27 * (1.0 / 3.0)],
        [0.15, 2.0, 0.15 * (1.0 / 3.0)],
        [0.30, 2.0, 0.15 * (1.0 / 3.0)],
      ),
      (
        [0.1, 3.0, 1.0],
        [6.0 * 0.1, 1.0, 2.0],
        [0.35, 2.0, 3.0],
        [7.0 * 0.05, 2.0, 3.0],
      ),
      (
        [0.0011, 4.0, 0.0011 * 0.2],
        [0.0032, 1.0, 0.00064],
        [0.0025, 2.0, 0.0005],
        [0.0025, 2.0, 0.001],
      ),
      (
        [0.5, 5.0, 1.5],
        [41.0 * 0.1, 1.0, 12.3],
        [3.2, 2.0, 9.6],
        [6.4, 2.0, 9.6],
      ),
    ] {
    let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
    let d = Dataset::new(["T", "U"], [t, u], [[1.0], [1.0]]).unwrap()
    let full = Dataset::new(["T", "U", "A", "B"], [t, u, a, b], [
      [1.0],
      [1.0],
      [2.0],
      [2.0],
    ]).unwrap()
    for
      (data, peers) in [
        (d, r),
        (full, full),
        (full, full.select([2, 3]).unwrap()),
      ] {
      for i in 0..<2 {
        let z = radial_refined(data, i, peers, VRS, output=true).unwrap()
        assert_eq(z.factor, 2.0)
        assert_eq(z.projected_outputs, [2.0])
        assert_eq(
          directional(data, i, peers, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
          1.0,
        )
        assert_true(
          additive(data, i, peers, VRS).unwrap().normalized_gain >= 1.0,
        )
      }
    }
  }
}

///|
test "doubling an input cannot remove the strict side of a product tick" {
  for
    (lo, hi, cap, h, height) in [
      (0.1, 6.0 * 0.1, 0.3, 6.0, 4.0),
      (0.001, 0.07100000000000001, 0.036, 3.0, 2.0),
      (0.1, 23.0 * 0.1, 1.2, 3.0, 2.0),
      (0.1, 33.0 * 0.1, 1.7, 3.0, 2.0),
    ] {
    let a = [lo, h, 2.0 * lo]
    let b = [hi, 1.0, 2.0 * hi]
    let t = [cap, height, 2.0 * cap]
    let next = (cap.reinterpret_as_int64() + 1L).reinterpret_as_double()
    let u = [cap, height, 2.0 * next]
    let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
    let d = Dataset::new(
      ["T", "U", "tick"],
      [t, u, [next, height, 2.0 * next]],
      [[1.0], [1.0], [1.0]],
    ).unwrap()
    for i in 0..<2 {
      assert_true(output_radial(d, i, r, VRS) is Err(Infeasible))
    }
    assert_eq(output_radial(d, 2, r, VRS).unwrap().factor, 2.0)
    let p = Dataset::new(["A", "B", "T", "U"], [a, b, t, u], [
      [2.0],
      [2.0],
      [1.0],
      [1.0],
    ]).unwrap()
    for i in [2, 3] {
      assert_eq(output_radial(p, i, p, VRS).unwrap().factor, 1.0)
    }
  }
}

///|
test "a half sized output copy retains the witnessed product midpoint" {
  for
    (a, b, t) in [
      (1.6, 1.8, 17.0 * 0.1),
      (0.4, 0.8, 6.0 * 0.1),
      (0.2, 1.0, 6.0 * 0.1),
      (1.8, 2.0, 19.0 * 0.1),
      (30.0 * 1.0e-6, 90.0 * 1.0e-6, 6.0e-5),
    ] {
    for copy in [false, true] {
      fn row(x : Double, y : Double) -> Array[Double] {
        if copy {
          [x / 2.0, y, x]
        } else {
          [x, y]
        }
      }
      let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
        row(a, 3.0),
        row(b, 1.0),
        row(t, 2.0),
      ]).unwrap()
      for r in [d, d.select([0, 1]).unwrap()] {
        let z = radial_refined(d, 2, r, VRS).unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[0], 0.5)
        assert_eq(z.weights[1], 0.5)
      }
    }
  }
}

///|
test "a strict convex interior observation is not a new unit witness" {
  let b = 4.200000000000001
  let t = (2.0 + b) / 2.0
  let d = Dataset::new(["A", "B", "T", "C"], [[1.0], [1.0], [2.0], [3.0]], [
    [2.0, 3.0, 1.0],
    [b, 1.0, b / 2.0],
    [t, 2.0, t / 2.0],
    [2.2, 2.5, 1.0],
  ]).unwrap()
  // C is strictly dominated by 0.8A + 0.2B, not by a single peer.
  for r in [d, d.select([0, 1, 3]).unwrap()] {
    let z = input_radial(d, 2, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights[0], 0.5)
    assert_eq(z.weights[1], 0.5)
  }
}

///|
test "a historical outer tick cannot displace the observed half unit" {
  let d = Dataset::new(
    ["T", "A", "B"],
    [[0.1, 2.0], [0.05, 3.0], [3.0 * 0.05, 1.0]],
    [[1.0], [2.0], [2.0]],
  ).unwrap()
  let old = Dataset::new(["C"], [[14.0 * 0.05, 0.5]], [[2.0]]).unwrap()
  for width in [1, 2] {
    let z = rolling_windows([old, d], width, VRS, output=true).unwrap()[1].results[0].unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights[z.weights.length() - 2], 0.5)
    assert_eq(z.weights[z.weights.length() - 1], 0.5)
  }
}

///|
test "a slack axis cannot decide whether an endpoint is a decimal tick" {
  let b = 14.0 * 0.1
  for h in [b / 4.0, 0.25] {
    let d = Dataset::new(
      ["T", "A", "B"],
      [[1.3, 2.0, 1.0], [1.2, 3.0, 0.3], [b, 1.0, h]],
      [[1.0], [2.0], [2.0]],
    ).unwrap()
    for r in [d, d.select([1, 2]).unwrap()] {
      let z = radial_refined(d, 0, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_false(strongly_efficient(d, 0, z).unwrap())
      assert_eq(
        directional(d, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "outer observations cannot erase an independently measured window bracket" {
  for
    (a, b, t, c, second, old_y, output) in [
      (3.0 * 0.1, 7.0 * 0.1, 0.5, 0.01, 5.0, 1.0, true),
      (3.0 * 0.05, 0.25, 0.2, 102.0 * 0.001, 4.0, 2.0, true),
      (0.1, 0.2, 3.0 * 0.05, 9.0 * 0.001, 4.0, 1.0, false),
      (3.0 * 0.05, 7.0 * 0.05, 0.25, 0.2, 2.5, 1.0, true),
      (0.9, 1.5, 12.0 * 0.1, 0.2, 0.5, 3.0, false),
      (0.9, 1.5, 12.0 * 0.1, 0.1, 0.5, 3.0, false),
    ] {
    let sides = [[t, 2.0], [a, 3.0], [b, 1.0]]
    let today = (if output {
      Dataset::new(["T", "A", "B"], sides, [[1.0], [2.0], [2.0]])
    } else {
      Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], sides)
    }).unwrap()
    let old = (if output {
      Dataset::new(["C"], [[c, second]], [[old_y]])
    } else {
      Dataset::new(["C"], [[old_y]], [[c, second]])
    }).unwrap()
    for width in [1, 2] {
      let z = rolling_windows([old, today], width, VRS, output~).unwrap()[1].results[0].unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      assert_eq(z.weights[z.weights.length() - 2], 0.5)
      assert_eq(z.weights[z.weights.length() - 1], 0.5)
    }
  }
}

///|
test "a finer spelling cannot fabricate a midpoint between two literal readings" {
  // 0.30 A + 0.65 B + 0.05 D strictly dominates C. Neither C nor the
  // target alone can supply missing product evidence at either endpoint.
  for (bound, ok) in [(0.7, true), (7.0 * 0.1, false)] {
    for extra in [false, true] {
      let r = (if extra {
        Dataset::new(["A", "B", "D", "C"], [[1.0], [1.0], [1.0], [3.0]], [
          [0.3, 3.0, 1.0],
          [1.1, 1.0, 1.0],
          [0.3, 1.0, 10.0],
          [0.78, 1.5, 1.1],
        ])
      } else {
        Dataset::new(["A", "B", "D"], [[1.0], [1.0], [1.0]], [
          [0.3, 3.0, 1.0],
          [1.1, 1.0, 1.0],
          [0.3, 1.0, 10.0],
        ])
      }).unwrap()
      let d = Dataset::new(["T"], [[2.0]], [[bound, 2.0, 1.0]]).unwrap()
      let result = input_radial(d, 0, r, VRS)
      if ok {
        assert_eq(result.unwrap().factor, 0.5)
      } else {
        assert_true(result is Err(Infeasible))
      }
    }
  }
  let pair = Dataset::new(["L", "H"], [[1.0], [1.0]], [[0.8, 3.0], [0.9, 1.0]]).unwrap()
  let targets = Dataset::new(["at", "above"], [[2.0], [2.0]], [
    [0.85, 2.0],
    [0.8500000000000001, 2.0],
  ]).unwrap()
  assert_eq(input_radial(targets, 0, pair, VRS).unwrap().factor, 0.5)
  assert_true(input_radial(targets, 1, pair, VRS) is Err(Infeasible))
}

///|
test "loosening a demand preserves a fractional product in the other units" {
  for
    (a, b, t, k) in [
      (0.0002, 0.009600000000000001, 0.004900000000000001, 0.5),
      (0.0005200000000000001, 0.0009000000000000001, 0.0007100000000000001, 4.0),
    ] {
    for demand in [t, t / 2.0] {
      let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
        [a, 3.0, a * k],
        [b, 1.0, b * k],
        [demand, 2.0, t * k],
      ]).unwrap()
      for r in [d, d.select([0, 1]).unwrap()] {
        let z = radial_refined(d, 2, r, VRS).unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[0], 0.5)
        assert_eq(z.weights[1], 0.5)
        assert_true(z.residual < 1.0e-15)
      }
    }
  }
}

///|
test "a dyadic copy cannot override an observed decimal marker on a mixed column" {
  // The first reading lies beyond the 47th tick. The binary midpoint
  // alone cannot certify the literal ceiling while this marker is known.
  for scale in [0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0] {
    fn row(v : Double, h : Double) -> Array[Double] {
      [v * scale, h, v]
    }
    let r = Dataset::new(
      ["A", "B", "C"],
      [
        row(4.700000000000001e-6, 3.0),
        row(7.2999999999999996e-6, 1.0),
        row(1.0e-7, 100.0),
      ],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    let tick = 6.0e-6
    let next = (tick.reinterpret_as_int64() + 1L).reinterpret_as_double()
    let d = Dataset::new(["T", "U"], [row(tick, 2.0), row(next, 2.0)], [
      [1.0],
      [1.0],
    ]).unwrap()
    assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
    assert_eq(output_radial(d, 1, r, VRS).unwrap().factor, 2.0)
  }
}

///|
test "a weaker extra quota cannot change the literal output budget" {
  let b = 33.0 * 0.1
  for
    (a3, b3, t3) in [
      (0.4, 4.0 * b, 6.8),
      (0.4, 4.0 * b, 14.0),
      (0.4, 10.0, 14.0),
      (0.8, 8.0 * b, 13.6),
    ] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[0.1, 3.0, a3], [b, 1.0, b3], [1.7, 2.0, t3]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    assert_true(
      output_radial(d, 2, d.select([0, 1]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(output_radial(d, 2, d, VRS).unwrap().factor, 1.0)
    assert_eq(
      directional(d, 2, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      0.0,
    )
  }
}

///|
test "dyadic output copies respect original literal and product midpoints" {
  for
    (a, b, t, k, h, feasible) in [
      (0.3, 1.1, 7.0 * 0.1, 0.5, 0.15, false),
      (0.3, 1.1, 7.0 * 0.1, 0.5, 0.5 * (7.0 * 0.1), false),
      (0.3, 1.1, 0.7, 0.5, 0.35, true),
      (
        0.04,
        94.0 * 0.01,
        0.49000000000000005,
        0.5,
        0.49000000000000005 * 0.5,
        true,
      ),
      (
        0.003,
        43.0 * 0.001,
        0.023000000000000003,
        0.25,
        0.023000000000000003 * 0.25,
        false,
      ),
    ] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [a, 3.0, k * a],
      [b, 1.0, k * b],
      [t, 2.0, h],
    ]).unwrap()
    let external = input_radial(d, 2, d.select([0, 1]).unwrap(), VRS)
    if feasible {
      assert_eq(external.unwrap().factor, 0.5)
    } else {
      assert_true(external is Err(Infeasible))
    }
    assert_eq(
      input_radial(d, 2, d, VRS).unwrap().factor,
      if feasible {
        0.5
      } else {
        1.0
      },
    )
  }
}

///|
test "a dominated interior peer preserves the original output bracket" {
  let d = Dataset::new(["A", "B", "T", "C"], [[1.0], [1.0], [2.0], [3.0]], [
    [0.2, 3.0],
    [1.0, 1.0],
    [6.0 * 0.1, 2.0],
    [0.4, 2.5],
  ]).unwrap()
  for r in [d, d.select([0, 1]).unwrap(), d.select([0, 1, 3]).unwrap()] {
    let z = input_radial(d, 2, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights[0], 0.5)
    assert_eq(z.weights[1], 0.5)
  }
}

///|
test "nearby micro unit budgets keep their attainable projection with an outlier" {
  for
    (lo, hi, n) in [
      (5.0e-6, 25.0 * 1.0e-6, 15.0),
      (1.5e-5, 71.0 * 1.0e-6, 43.0),
      (5.0e-6, 71.0 * 1.0e-6, 38.0),
      (1.0e-5, 20.0 * 1.0e-6, 15.0),
    ] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[lo, 3.0], [hi, 1.0], [1.0e-6, 100.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    let d = Dataset::new(["T", "U"], [[n * 1.0e-6, 2.0], [n / 1.0e6, 2.0]], [
      [1.0],
      [1.0],
    ]).unwrap()
    for i in 0..<2 {
      let z = output_radial(d, i, r, VRS).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights, [0.5, 0.5, 0.0])
    }
  }
}

///|
test "an improved third activity cannot remove a witnessed midpoint" {
  for cost in [1.0, 0.99, 0.8] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [cost], [2.0]], [
      [2.1, 3.0],
      [2.7, 1.0],
      [2.25, 1.0],
      [24.0 * 0.1, 2.0],
    ]).unwrap()
    for r in [d, d.select([0, 1, 2]).unwrap(), d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 3, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(
        directional(d, 3, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
        0.5,
      )
      assert_eq(additive(d, 3, r, VRS).unwrap().normalized_gain, 0.5)
    }
  }
}

///|
test "a scaled interval cannot displace a decimal anchor at a quarter share" {
  let b = 269.0 * 0.1
  for (h, cap) in [(2.0 * b, 60.0), (50.0, 60.0), (2.0 * b, 13.6)] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[0.1, 5.0, 0.2], [b, 1.0, h], [6.8, 4.0, cap]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    assert_true(
      output_radial(d, 2, d.select([0, 1]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(output_radial(d, 2, d, VRS).unwrap().factor, 1.0)
    assert_eq(
      directional(d, 2, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      0.0,
    )
  }
}

///|
test "a historical off-frontier product cannot shift the literal quarter share" {
  let old = Dataset::new(["C"], [[3.0 * 0.1, 6.0]], [[0.5]]).unwrap()
  let today = Dataset::new(
    ["T", "A", "B"],
    [[0.3, 4.0], [0.1, 5.0], [0.9, 1.0]],
    [[1.0], [2.0], [2.0]],
  ).unwrap()
  for width in [1, 2] {
    let z = rolling_windows([old, today], width, VRS, output=true).unwrap()[1].results[0].unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights[z.weights.length() - 2], 0.75)
    assert_eq(z.weights[z.weights.length() - 1], 0.25)
  }
}

///|
test "unit conversion preserves the source spelling of an ambiguous midpoint" {
  // Raw Double arrays cannot identify which unit was recorded first.
  // Explicit rescaling must preserve each source, even when the two
  // resulting visible panels are bit-identical to the other's source.
  let fine = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
    [0.8, 3.0],
    [0.9, 1.0],
    [17.0 * 0.05, 2.0],
  ]).unwrap()
  let coarse = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
    [1.6, 3.0],
    [1.8, 1.0],
    [17.0 * 0.1, 2.0],
  ]).unwrap()
  for d in [fine, fine.rescale([1.0], [2.0, 1.0]).unwrap()] {
    assert_true(
      input_radial(d, 2, d.select([0, 1]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(input_radial(d, 2, d, VRS).unwrap().factor, 1.0)
  }
  for d in [coarse, coarse.rescale([1.0], [0.5, 1.0]).unwrap()] {
    assert_eq(
      input_radial(d, 2, d.select([0, 1]).unwrap(), VRS).unwrap().factor,
      0.5,
    )
    assert_eq(input_radial(d, 2, d, VRS).unwrap().factor, 0.5)
  }
}

///|
test "a known coarse unit prevents a spurious finer grid at one isolated bound" {
  // Half the sum of the shortest endpoint decimals is 0.00000320000000000000051.
  // It lies above both the middle budget and its immediate successor.
  let r = Dataset::new(
    ["A", "B", "C"],
    [[2.0000000000000002e-7, 3.0], [6.200000000000001e-6, 1.0], [1.0e-7, 100.0]],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  let center = 3.2e-6
  for shift in [-1L, 0L, 1L, 2L] {
    let v = (center.reinterpret_as_int64() + shift).reinterpret_as_double()
    let d = Dataset::new(["T"], [[v, 2.0]], [[1.0]]).unwrap()
    let result = output_radial(d, 0, r, VRS)
    if shift < 2L {
      assert_true(result is Err(Infeasible))
    } else {
      assert_eq(result.unwrap().factor, 2.0)
    }
  }
}

///|
test "a fractional product interval is stable on both sides of the central reading" {
  for
    (a, b, t, h, share) in [
      (
        1.0000000000000001e-7, 2.4000000000000003e-7, 1.7000000000000001e-7, 3.0,
        0.5,
      ),
      (
        0.0023000000000000004, 0.0045000000000000005, 0.0034000000000000002, 3.0,
        0.5,
      ),
      (0.00035, 0.004350000000000001, 0.00385, 9.0, 0.125),
    ] {
    let r = Dataset::new(["A", "B"], [[a, h], [b, 1.0]], [[2.0], [2.0]]).unwrap()
    for shift in [-1L, 0L, 1L] {
      let v = (t.reinterpret_as_int64() + shift).reinterpret_as_double()
      let d = Dataset::new(["T"], [[v, 2.0]], [[1.0]]).unwrap()
      let result = radial_refined(d, 0, r, VRS, output=true)
      if h == 9.0 && shift < 0L {
        assert_true(result is Err(Infeasible))
      } else {
        let z = result.unwrap()
        assert_eq(z.factor, 2.0)
        near(z.weights[0], share)
        assert_eq(
          directional(d, 0, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
          1.0,
        )
      }
    }
  }
}

///|
test "the lower neighboring demand retains the same two subunit witnesses" {
  let t = 0.0001
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [1.9999999999999998e-5, 3.0],
    [0.00017999999999999998, 1.0],
  ]).unwrap()
  for shift in [-1L, 0L, 1L] {
    let v = (t.reinterpret_as_int64() + shift).reinterpret_as_double()
    let d = Dataset::new(["T"], [[2.0]], [[v, 2.0]]).unwrap()
    let z = input_radial(d, 0, r, VRS)
    if shift <= 0L {
      assert_eq(z.unwrap().factor, 0.5)
    } else {
      assert_true(z is Err(Infeasible))
    }
  }
}

///|
test "a finer marker cannot replace a coarser witnessed third share" {
  for cost in [1.0, 0.99] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [cost], [2.0]], [
      [34.0 * 0.1, 4.0],
      [4.0, 1.0],
      [0.01, 1.0],
      [38.0 * 0.1, 2.0],
    ]).unwrap()
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let z = radial_refined(d, 3, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 1.0 / 3.0)
      assert_eq(z.weights[1], 2.0 / 3.0)
      assert_eq(z.weights[2], 0.0)
      assert_eq(
        directional(d, 3, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
        0.5,
      )
      assert_eq(additive(d, 3, r, VRS).unwrap().normalized_gain, 0.5)
    }
  }
}

///|
test "a directly reversible midpoint does not need a doubled or slack copy" {
  let b = 17.0 * 0.0001
  for
    (h, t) in [(0.0, 0.0), (2.0 * b, 0.0018), (2.0 * b, 0.004), (0.003, 0.004)] {
    let xs = if h == 0.0 {
      [[0.0001, 3.0], [b, 1.0], [0.0009, 2.0]]
    } else {
      [[0.0001, 3.0, 0.0002], [b, 1.0, h], [0.0009, 2.0, t]]
    }
    let d = Dataset::new(["A", "B", "T"], xs, [[2.0], [2.0], [1.0]]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_false(strongly_efficient(d, 2, z).unwrap())
      assert_eq(
        directional(d, 2, r, VRS, Array::make(xs[0].length(), 0.0), [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "another payoff cannot remove a strict marker on a fixed input budget" {
  let t = Dataset::new(["T"], [[1.2, 2.0]], [[1.0]]).unwrap()
  for y in [0.5, 2.0, 3.0] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[0.1, 3.0], [23.0 * 0.1, 1.0], [0.2, 4.0]],
      [[2.0], [2.0], [y]],
    ).unwrap()
    assert_true(output_radial(t, 0, r, VRS) is Err(Infeasible))
    assert_true(additive(t, 0, r, VRS) is Err(Infeasible))
    assert_true(directional(t, 0, r, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible))
  }
}

///|
test "dominated history cannot hide a half tick or shift a quarter share" {
  let now = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
    [35.0 * 0.01, 2.0],
    [0.1, 3.0],
    [0.6, 1.0],
  ]).unwrap()
  for c in [0.01, 0.02] {
    let old = Dataset::new(["C"], [[3.0]], [[c, 0.5]]).unwrap()
    let z = rolling_windows([old, now], 2, VRS).unwrap()[1].results[0].unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights, [0.0, 0.0, 0.5, 0.5])
  }
  let old = Dataset::new(["C"], [[7.0 * 0.1, 2.0]], [[0.5]]).unwrap()
  let now = Dataset::new(
    ["T", "A", "B"],
    [[0.3, 4.0], [0.1, 5.0], [0.9, 1.0]],
    [[1.0], [2.0], [2.0]],
  ).unwrap()
  for width in [1, 2] {
    let z = rolling_windows([old, now], width, VRS, output=true).unwrap()[1].results[0].unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights[z.weights.length() - 2], 0.75)
    assert_eq(z.weights[z.weights.length() - 1], 0.25)
  }
}

///|
test "reversing supporting peers cannot change a convex dominance certificate" {
  // The first coordinate misses the bound strictly at the weight fixed by
  // the second one. Neither bracketing pair is a uniform product grid.
  for order in [[0, 1, 2, 3], [1, 0, 2, 3], [2, 1, 0, 3]] {
    let names = order.map(fn(i) { ["A", "B", "C", "T"][i] })
    let x = [[0.6, 9.0], [38.0 * 0.1, 1.0], [14.0 * 0.1, 7.0], [2.2, 5.0]]
    let y = [[0.3, 9.0], [7.0 * 0.1, 1.0], [0.58, 3.4], [35.0 * 0.01, 8.0]]
    let one = [[1.0], [1.0], [2.0], [2.0]]
    let two = [[2.0], [2.0], [1.0], [1.0]]
    let d = Dataset::new(
      names,
      order.map(fn(i) { x[i] }),
      order.map(fn(i) { two[i] }),
    ).unwrap()
    let e = Dataset::new(
      names,
      order.map(fn(i) { one[i] }),
      order.map(fn(i) { y[i] }),
    ).unwrap()
    assert_true(
      output_radial(d, 3, d.select([0, 1, 2]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_true(
      input_radial(e, 3, e.select([0, 1, 2]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(output_radial(d, 3, d, VRS).unwrap().factor, 1.0)
    assert_eq(input_radial(e, 3, e, VRS).unwrap().factor, 1.0)
    assert_eq(additive(e, 3, e, VRS).unwrap().normalized_gain, 0.0)
  }
}

///|
test "improving an off-grid activity does not break a bracketing pair" {
  for
    (cost, extra, a, b, t, w) in [
      (1.0, [0.385, 0.5], [0.5, 3.0], [7.0 * 0.1, 1.0], [6.0 * 0.1, 2.0], 0.5),
      (0.99, [0.385, 0.5], [0.5, 3.0], [7.0 * 0.1, 1.0], [6.0 * 0.1, 2.0], 0.5),
      (
        2.0,
        [4.5, 3.4999999999999996],
        [4.2, 5.0],
        [5.0, 1.0],
        [48.0 * 0.1, 2.0],
        0.25,
      ),
      (2.0, [4.5, 3.5], [4.2, 5.0], [5.0, 1.0], [48.0 * 0.1, 2.0], 0.25),
      (
        2.0,
        [4.5, 3.5000000000000004],
        [4.2, 5.0],
        [5.0, 1.0],
        [48.0 * 0.1, 2.0],
        0.25,
      ),
    ] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [cost], [2.0]], [
      a, b, extra, t,
    ]).unwrap()
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let z = radial_refined(d, 3, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], w)
      assert_eq(z.weights[1], 1.0 - w)
      assert_eq(z.weights[2], 0.0)
    }
  }
}

///|
test "a loose copy cannot move a limit to the neighboring product tick" {
  for high in [0.051500000000000004, 0.05] {
    let d = Dataset::new(
      ["T", "A", "B"],
      [[0.052, 2.0, 0.06], [0.001, 3.0, 0.0005], [103.0 * 0.001, 1.0, high]],
      [[1.0], [2.0], [2.0]],
    ).unwrap()
    let r = d.select([1, 2]).unwrap()
    assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
    assert_true(
      directional(d, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
    )
    assert_eq(output_radial(d, 0, d, VRS).unwrap().factor, 1.0)
  }
}

///|
test "a history-only marker cannot turn literal endpoints into a product grid" {
  let now = Dataset::new(["T", "A", "B"], [[2.0], [1.0], [1.0]], [
    [35.0 * 0.01, 2.0],
    [0.15, 3.0],
    [0.55, 1.0],
  ]).unwrap()
  for v in [0.01, 0.02] {
    let old = Dataset::new(["C"], [[3.0]], [[v, 0.5]]).unwrap()
    for width in [1, 2] {
      let z = rolling_windows([old, now], width, VRS).unwrap()[1].results[0].unwrap()
      assert_eq(z.factor, 1.0)
      assert_eq(z.weights[width - 1], 1.0)
    }
  }
}

///|
test "an observed unit still fixes ratios outside the frontier interval" {
  let d = Dataset::new(["T"], [[0.24]], [[66.0 * 0.000001, 0.0059]]).unwrap()
  let r = Dataset::new(["A", "B"], [[0.01], [0.98]], [
    [29.0 * 0.000001, 52.0 * 0.0001],
    [0.000001, 0.0001],
  ]).unwrap()
  // The first output alone requires 66/29 of A; B has strictly
  // lower output per input on both axes. 66/(29*24) = 11/116.
  let z = radial_refined(d, 0, r, CRS).unwrap()
  assert_eq(z.weights, [66.0 / 29.0, 0.0])
  assert_eq(z.factor, 11.0 / 116.0)
  assert_eq(output_radial(d, 0, r, CRS).unwrap().factor, 116.0 / 11.0)
}

///|
test "a decimal budget retains its exact midpoint before and after exclusion" {
  let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [4.0], [2.0]], [
    [0.01, 3.0, 0.03],
    [0.17, 1.0, 0.51],
    [0.04, 2.5, 0.13],
    [0.09, 2.0, 0.27],
  ]).unwrap()
  let s = sensitivity(d, 3, d, VRS).unwrap()
  assert_eq(s.baseline.factor, 0.5)
  assert_eq(s.baseline.weights, [0.5, 0.5, 0.0, 0.0])
  assert_eq(s.exclusions[2].result.unwrap().factor, 0.5)
}

///|
test "reversing the two peers cannot select another conversion factor" {
  for swap in [false, true] {
    let a = [4.8, 6.0, 33.6]
    let b = [6.3, 1.0, 44.1]
    let d = Dataset::new(
      if swap {
        ["B", "A", "T"]
      } else {
        ["A", "B", "T"]
      },
      [[1.0], [1.0], [2.0]],
      [
        if swap {
          b
        } else {
          a
        },
        if swap {
          a
        } else {
          b
        },
        [51.0 * 0.1, 5.0, 35.7],
      ],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = input_radial(d, 2, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[if swap { 1 } else { 0 }], 0.8)
      assert_eq(z.weights[if swap { 0 } else { 1 }], 0.2)
      assert_eq(additive(d, 2, r, VRS).unwrap().normalized_gain, 0.5)
    }
  }
}

///|
test "a weaker output demand preserves the measured limit on another axis" {
  let v = 19.0 * 0.1
  let d = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    [1.0, 3.0, 0.3],
    [2.8, 1.0, 0.84],
    [v, 2.0, v * 0.3],
    [v, 2.0, 0.15],
  ]).unwrap()
  for r in [d, d.select([0, 1]).unwrap()] {
    for i in [2, 3] {
      let z = radial_refined(d, i, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(
        directional(d, i, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
        0.5,
      )
    }
  }
}

///|
test "the original marker still identifies a reversible midpoint across frontier changes" {
  for c in [0.5, 2.0, 2.0000000000000004, 3.0] {
    let d = Dataset::new(
      ["A", "B", "C", "T"],
      [[0.0001, 3.0], [17.0 * 0.0001, 1.0], [0.0002, 4.0], [0.0009, 2.0]],
      [[2.0], [2.0], [c], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let z = radial_refined(d, 3, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
      assert_false(strongly_efficient(d, 3, z).unwrap())
    }
  }
}

///|
test "an unrelated cost does not decide the resolution of a one third share" {
  for c in [1.0, 0.99] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [c], [2.0]], [
      [0.4, 4.0],
      [1.0, 1.0],
      [0.2, 0.5],
      [6.0 * 0.1, 3.0],
    ]).unwrap()
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let z = input_radial(d, 3, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 2.0 / 3.0)
      assert_eq(z.weights[1], 1.0 / 3.0)
      assert_eq(z.weights[2], 0.0)
    }
  }
}

///|
test "equivalent limits retain the same supporting mixture after relaxing one output" {
  let v = 7.0 * 0.1
  for
    (a, b, t, u, w) in [
      (
        [0.3, 3.0, 0.3 * 1.3],
        [1.1, 1.0, 1.1 * 1.3],
        [v, 2.0, v * 1.3],
        [v, 2.0, 0.91],
        0.5,
      ),
      (
        [0.008, 6.0, 0.012],
        [0.073, 1.0, 0.073 * 1.5],
        [0.034, 4.0, 0.051],
        [0.017, 4.0, 0.051],
        0.4,
      ),
      (
        [4.0e-6, 3.0, 6.0e-6],
        [50.0 * 1.0e-6, 1.0, 7.5e-5],
        [2.7e-5, 2.0, 4.05e-5],
        [1.35e-5, 2.0, 4.05e-5],
        0.5,
      ),
    ] {
    let d = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
      a, b, t, u,
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      for i in [2, 3] {
        let z = radial_refined(d, i, r, VRS).unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[0], 1.0 - w)
        assert_eq(z.weights[1], w)
        assert_eq(
          directional(d, i, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
          0.5,
        )
      }
    }
  }
}

///|
test "improving a slack resource cannot remove a one third mixture" {
  for h in [0.8, 7.0 * 0.1] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[0.2, 4.0, 0.1], [14.0 * 0.1, 1.0, h], [0.6, 3.0, 1.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 2.0 / 3.0)
      assert_eq(z.weights[1], 1.0 / 3.0)
      assert_eq(
        directional(d, 2, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a zero weight peer crossing the frontier cannot erase a binding output" {
  for c in [1.0, 0.9999999999999999, 0.99] {
    for
      (ys, w) in [
        ([[0.9, 4.0], [1.8, 1.0], [0.1, 0.5], [12.0 * 0.1, 3.0]], 1.0 / 3.0),
        ([[1.8, 3.0], [3.0, 1.0], [2.1, 0.5], [24.0 * 0.1, 2.0]], 0.5),
      ] {
      let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [c], [2.0]], ys).unwrap()
      for r in [d, d.select([0, 1, 2]).unwrap()] {
        let z = radial_refined(d, 3, r, VRS).unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[1], w)
        assert_eq(z.weights[2], 0.0)
        assert_eq(additive(d, 3, r, VRS).unwrap().normalized_gain, 0.5)
        assert_eq(
          directional(d, 3, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
          0.5,
        )
      }
    }
  }
}

///|
test "a fully measured chord does not reach one double beyond the product tick" {
  let u = 1.0e-8
  for (n, m) in [(6.0, 5.0), (24.0, 23.0)] {
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [[u, n], [n * u, 1.0]]).unwrap()
    let t = m * u
    let above = (t.reinterpret_as_int64() + 1L).reinterpret_as_double()
    let d = Dataset::new(["T", "U"], [[3.0], [3.0]], [[t, 2.0], [above, 2.0]]).unwrap()
    assert_eq(input_radial(d, 0, r, VRS).unwrap().factor, 1.0 / 3.0)
    assert_true(input_radial(d, 1, r, VRS) is Err(Infeasible))
  }
}

///|
test "a finer decimal shift cannot promote a point beyond the midpoint" {
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [1.9999999999999998e-5 * 4.0, 3.0],
    [0.00017999999999999998 * 4.0, 1.0],
  ]).unwrap()
  for v in [0.0001, 0.00010000000000000002] {
    let d = Dataset::new(["T"], [[2.0]], [[v * 4.0, 2.0]]).unwrap()
    assert_true(input_radial(d, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "secondary optimum must consider both full readings even if both are feasible" {
  // x+y=1, x<=0.6. The relaxation minimizes x+2y at (0.6,0.4).
  // There x+5y < 4x+2y, but the latter wins at (0,1).
  let a = [[1.0, 5.0], [1.0, 1.0], [-1.0, -1.0], [1.0, 0.0]].map(fn(r) {
    r.map(precise)
  })
  let b = [6.0, 1.0, -1.0, 0.6].map(precise)
  let alternatives = [(0, [4.0, 2.0].map(precise))]
  let sol = solve_model(
    a,
    b,
    [0.0, 0.0],
    1000,
    slack_weights=[precise(1.0)],
    alternatives~,
  ).unwrap()
  assert_eq(sol.slack_objective, 4.0)
  assert_eq(sol.values, [0.0, 1.0])
  assert_true(
    solve_model(
      a,
      b,
      [0.0, 0.0],
      sol.iterations - 1,
      slack_weights=[precise(1.0)],
      alternatives~,
    )
    is Err(IterationLimit),
  )
}

///|
test "an inefficient input combination cannot set the scale by improving its output" {
  // A and B are the only possible endpoints: C is strictly more
  // expensive in both inputs than A. A rise in output cannot affect
  // the input feasibility of their unique intersection.
  for
    (a, b, t, c, w) in [
      ([3.0 * 0.1, 4.0], [5.1, 1.0], [3.5, 2.0], [1.6, 4.5], 2.0 / 3.0),
      ([0.7, 4.0], [19.0 * 0.1, 1.0], [1.5, 2.0], [1.8, 4.5], 2.0 / 3.0),
      ([1.4, 5.0], [82.0 * 0.1, 1.0], [3.1, 4.0], [5.2, 5.5], 0.25),
    ] {
    let d = Dataset::new(["T"], [t], [[1.0]]).unwrap()
    for price in [1.0, 2.0, 2.01] {
      let r = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [price]]).unwrap()
      let sol = radial_refined(d, 0, r, VRS, output=true).unwrap()
      assert_eq(sol.factor, 2.0)
      assert_eq(sol.weights[1], w)
      assert_eq(sol.weights[2], 0.0)
    }
  }
}

///|
test "a looser target preserves the same peers on a reversible axis" {
  // The lower bound on input is 1. The second output caps B's
  // weight, while one of the proportional outputs forces that share.
  for
    (a, b, t, u, share) in [
      (
        [12.0 * 0.0001, 4.0, 0.0036],
        [0.0027, 1.0, 0.0081],
        [0.0017, 3.0, 0.0051],
        [0.001, 3.0, 0.0051],
        1.0 / 3.0,
      ),
      (
        [4.7, 4.0, 4.7 * 0.1],
        [5.0, 1.0, 0.5],
        [48.0 * 0.1, 3.0, 48.0 * 0.1 * 0.1],
        [48.0 * 0.1, 3.0, 0.48000000000000004],
        1.0 / 3.0,
      ),
    ] {
    let d = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
      a, b, t, u,
    ]).unwrap()
    for r in [d, d.select([1, 0]).unwrap()] {
      for i in [2, 3] {
        let z = radial_refined(d, i, r, VRS).unwrap()
        assert_eq(z.factor, 0.5)
        near(z.weights[if r.size() == 2 { 0 } else { 1 }], share)
        assert_eq(
          directional(d, i, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
          0.5,
        )
      }
    }
  }
}

///|
test "a directly observed subdivision certifies decimal endpoints without a duplicate limit" {
  let d = Dataset::new(
    ["A", "B", "C", "T", "U"],
    [[1.0], [1.0], [1.0], [2.0], [2.0]],
    [
      [0.225, 3.0, 0.9],
      [0.375, 1.0, 1.5],
      [0.025, 2.0, 3.0 * 0.4],
      [3.0 * 0.1, 2.0, 3.0 * 0.4],
      [3.0 * 0.1, 2.0, 1.0],
    ],
  ).unwrap()
  for r in [d, d.select([0, 1, 2]).unwrap()] {
    for i in [3, 4] {
      let z = radial_refined(d, i, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
    }
  }
}

///|
test "a better input endpoint preserves the exact binary midpoint" {
  assert_eq(
    precise(4.600000000000001).add(precise(8.2)).compare(precise(12.8)),
    0,
  )
  for x in [4.600000000000001, 4.6000000000000005, 4.6] {
    let d = Dataset::new(["A", "B", "T"], [[x, 3.0], [8.2, 1.0], [6.4, 2.0]], [
      [2.0],
      [2.0],
      [1.0],
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
    }
  }
}

///|
test "a strictly slack coordinate cannot displace a measured intersection" {
  for x in [0.6, 6.0 * 0.1, 0.7] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [0.2, 3.0, 0.1],
      [1.2, 1.0, x],
      [7.0 * 0.1, 2.0, 0.05],
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[1], 0.5)
    }
  }
  for x in [0.8, 7.0 * 0.1] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[0.05, 4.0, 0.1], [35.0 * 0.01, 1.0, x], [0.15, 3.0, 14.0 * 0.1]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[1], 1.0 / 3.0)
    }
  }
}

///|
test "the price of a strictly inferior reading cannot erase or create a face" {
  for
    (a, b, t, c, output, possible) in [
      (
        [0.03, 3.0],
        [0.042, 1.0],
        [36.0 * 0.001, 2.0],
        [0.0001, 0.5],
        false,
        true,
      ),
      (
        [0.9, 5.0],
        [2.1, 1.0],
        [12.0 * 0.1, 4.0],
        [0.9 * 0.025, 0.5],
        false,
        false,
      ),
      ([0.1, 4.0], [19.0 * 0.1, 1.0], [0.7, 3.0], [1.0, 5.0], true, false),
      // B needs at least 1/6. Without an observed unit, the exact
      // decimal sum 5*0.0009 + 0.015300000000000001 exceeds 6*0.0033.
      (
        [0.0009, 7.0],
        [153.0 * 0.0001, 1.0],
        [0.0033, 6.0],
        [9.0 * 0.0001, 7.5],
        true,
        false,
      ),
    ] {
    for price in [1.0, 0.99, 2.0, 2.01, 3.0] {
      let ids = ["A", "B", "C", "T"]
      let d = (if output {
        Dataset::new(ids, [a, b, c, t], [[2.0], [2.0], [price], [1.0]])
      } else {
        Dataset::new(ids, [[1.0], [1.0], [price], [2.0]], [a, b, c, t])
      }).unwrap()
      for r in [d.select([0, 1]).unwrap(), d.select([0, 1, 2]).unwrap()] {
        let z = radial_refined(d, 3, r, VRS, output~)
        if possible {
          assert_eq(z.unwrap().factor, 0.5)
        } else {
          assert_true(z is Err(Infeasible))
        }
      }
    }
  }
}

///|
test "a literal neighbor at the target is not a competing bracketing interval" {
  // B is capped at a half by the second output. A and B attain the
  // global lower bound on cost. The more expensive third observation
  // cannot be necessary merely because it spells the center as 0.3.
  for cost in [0.5, 1.0, 2.0, 4.0, 8.0] {
    let d = Dataset::new(["T"], [[cost]], [[3.0 * 0.1, 2.0]]).unwrap()
    for h in [2.5, 3.0, 3.5] {
      let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [4.0]], [
        [0.1, 3.0],
        [0.5, 1.0],
        [0.3, h],
      ]).unwrap()
      for tech in [VRS, NIRS] {
        let z = radial_refined(d, 0, r, tech).unwrap()
        assert_eq(z.factor, 1.0 / cost)
        assert_eq(z.weights, [0.5, 0.5, 0.0])
      }
    }
  }
}

///|
test "exact midpoints survive exponent shifts and multi-ulp improvements" {
  let cases = [[1.000000000000001, 4.999999999999999, 3.0]]
  for
    a in [
      0.006800000000000002, 0.006800000000000001, 0.0068000000000000005, 0.0068,
    ] {
    cases.push([a, 0.0096, 0.0082])
  }
  for v in cases {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[v[0], 3.0], [v[1], 1.0], [v[2], 2.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
    }
  }
}

///|
test "a scaled redundant output cannot manufacture a new measurement unit" {
  // The second output limits B to a half. The first cannot exceed
  // 2.3, strictly below the requested value, whatever output 3 is.
  for v in [2.88, 2.89] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [2.2, 3.0, 2.64],
      [2.4, 1.0, v],
      [23.0 * 0.1, 2.0, 1.32],
    ]).unwrap()
    assert_true(
      input_radial(d, 2, d.select([0, 1]).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(input_radial(d, 2, d, VRS).unwrap().factor, 1.0)
    assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
  }
}

///|
test "a cheaper interior tick cannot displace a binding quarter share" {
  let d = Dataset::new(["T"], [[2.0]], [[26.0 * 0.0001, 2.0]]).unwrap()
  for c in [1.0, 0.5] {
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [c]], [
      [0.0014, 5.0],
      [0.003, 1.0],
      [0.002, 1.0],
    ]).unwrap()
    let z = radial_refined(d, 0, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights, [0.25, 0.75, 0.0])
  }
}

///|
test "a decimal ratio strictly inside the allowance survives conversion" {
  for v in [0.00005699999999999999, 57.0 * 0.000001] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [
        [0.000036, 5.0, 0.000054],
        [0.000044, 1.0, 0.000066],
        [38.0 * 0.000001, 4.0, v],
      ],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.75)
      near(z.weights[1], 0.25)
    }
  }
}

///|
test "a relaxed copy cannot displace the one-to-four solution in either orientation" {
  let ids = ["A", "B", "T", "U"]
  let x = [[1.0], [1.0], [2.0], [2.0]]
  let a = Dataset::new(
    ids,
    [
      [7.0 * 0.05, 6.0, 1.05],
      [0.6, 1.0, 3.0 * 0.6],
      [0.55, 2.0, 1.65],
      [0.6, 2.0, 1.65],
    ],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  let b = Dataset::new(ids, x, [
    [0.01, 6.0, 0.0001],
    [0.21, 1.0, 0.0021],
    [0.17, 2.0, 0.0017000000000000001],
    [0.16999999999999998, 2.0, 0.0017000000000000001],
  ]).unwrap()
  let c = Dataset::new(ids, x, [
    [0.12, 6.0, 0.36],
    [0.92, 1.0, 2.7600000000000002],
    [0.28, 5.0, 0.8400000000000001],
    [0.14, 5.0, 0.8400000000000001],
  ]).unwrap()
  for (d, output, w) in [(a, true, 0.2), (b, false, 0.2), (c, false, 0.8)] {
    for r in [d, d.select([0, 1]).unwrap()] {
      let rows = evaluate(d, r, VRS, output~, refine=true)
      for i in [2, 3] {
        let z = rows[i].unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        near(z.weights[0], w)
        near(z.weights[1], 1.0 - w)
      }
    }
  }
}

///|
test "a tie on the other resource cannot promote a closer tick into an endpoint" {
  let d = Dataset::new(["T"], [[0.7, 3.0]], [[1.0]]).unwrap()
  for v in [2.0, 3.0] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[0.1, 4.0], [19.0 * 0.1, 1.0], [1.0, 4.0]],
      [[2.0], [2.0], [v]],
    ).unwrap()
    assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "improving a redundant coordinate preserves the original measured trade-off" {
  let u = 0.0001
  for v in [0.00045, 0.0005] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [8.0 * u, 3.0, 4.0 * u],
      [10.0 * u, 1.0, v],
      [9.0 * u, 2.0, u],
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
    }
  }
  for v in [0.0121, 110.0 * u] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[5.0 * u, 6.0, 10.0 * u], [55.0 * u, 1.0, v], [0.0015, 5.0, 220.0 * u]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.8)
      near(z.weights[1], 0.2)
    }
  }
}

///|
test "an exponent-shifted midpoint retains its original counts after relaxation" {
  let t = 15.0 * 0.000001
  for v in [t, 1.5 * t] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [
        [0.000012, 3.0, 0.000003],
        [0.000018, 1.0, 0.0000045],
        [v, 2.0, t * 0.25],
      ],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
    }
  }
}

///|
test "an exactly reversible decimal copy retains measured counts with a common divisor" {
  let t = 9.0 * 0.001
  for v in [t, t * 0.5] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [0.006, 3.0, 0.003],
      [0.012, 1.0, 0.006],
      [v, 2.0, t * 0.5],
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
    }
  }
}

///|
test "a conversion calibrated at a tighter ordinate never invalidates self evaluation" {
  let t = 0.0000035000000000000004
  for v in [t, t * 0.5] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [0.0000004, 3.0, 0.0000008],
      [66.0 * 0.0000001, 1.0, 132.0 * 0.0000001],
      [v, 2.0, 2.0 * t],
    ]).unwrap()
    for r in [d, d.select([1, 0, 2]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS).unwrap()
      assert_eq(z.factor, 1.0)
      assert_eq(z.weights, [0.0, 0.0, 1.0])
      assert_eq(z.projected_outputs, [v, 2.0, 2.0 * t])
      assert_eq(additive(d, 2, r, VRS).unwrap().normalized_gain, 0.0)
    }
    assert_true(
      input_radial(d, 2, d.select([0, 1]).unwrap(), VRS) is Err(Infeasible),
    )
  }
}

///|
test "relaxing either of two calibrated limits preserves the attainable frontier" {
  let ids = ["A", "B", "T", "U"]
  let d1 = Dataset::new(ids, [[1.0], [1.0], [2.0], [2.0]], [
    [0.0002, 3.0, 0.0006],
    [0.001, 1.0, 0.003],
    [6.0 * 0.0001, 2.0, 18.0 * 0.0001],
    [0.0005, 2.0, 18.0 * 0.0001],
  ]).unwrap()
  let d2 = Dataset::new(
    ids,
    [
      [0.01, 3.0, 0.07],
      [0.55, 1.0, 3.8500000000000005],
      [0.28, 2.0, 1.96],
      [0.28, 2.0, 1.9600000000000002],
    ],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  for (d, output, factor) in [(d1, false, 0.5), (d2, true, 2.0)] {
    for r in [d, d.select([0, 1]).unwrap()] {
      for i in [2, 3] {
        for refine in [false, true] {
          let z = evaluate(d, r, VRS, output~, refine~)[i].unwrap()
          assert_eq(z.factor, factor)
          // The exact binary bounds can leave a few ULPs of room at the midpoint.
          assert_true((z.weights[0] - 0.5).abs() <= 1.0e-14)
          assert_true((z.weights[1] - 0.5).abs() <= 1.0e-14)
          if output {
            assert_eq(z.projected_outputs, [2.0])
          } else {
            assert_eq(z.projected_inputs, [1.0])
          }
          if r.size() == 4 {
            assert_eq(z.weights[2], 0.0)
            assert_eq(z.weights[3], 0.0)
          }
        }
      }
    }
  }
}

///|
test "each binary decrement of an endpoint preserves a certified half share" {
  for a in [1.0, 0.9999999999999999, 0.9999999999999998] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[a, 3.0], [12.0 * 0.1, 1.0], [1.1, 2.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      // Improving A widens the feasible interval, so B need not be exactly half.
      assert_true((z.weights[1] - 0.5).abs() <= 1.0e-14)
      if r.size() == 3 {
        assert_eq(z.weights[2], 0.0)
      }
      assert_eq(z.projected_outputs, [2.0])
    }
  }
}

///|
test "an unrelated slack ordinate cannot move a displaced fixed bound" {
  for b in [27.49, 27.5, 27.51] {
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
      [0.3, 3.0, 7.5],
      [1.1, 1.0, b],
      [7.0 * 0.1, 2.0, 1.0],
    ]).unwrap()
    for refine in [false, true] {
      let r = d.select([0, 1]).unwrap()
      assert_true(
        evaluate(d, r, VRS, output=false, refine~)[2] is Err(Infeasible),
      )
      let z = evaluate(d, d, VRS, output=false, refine~)[2].unwrap()
      assert_eq(z.factor, 1.0)
      assert_eq(z.weights, [0.0, 0.0, 1.0])
    }
  }
}

///|
test "a tied but dominated output bundle cannot choose its measuring unit by price" {
  for c in [1.0, 0.99, 0.5] {
    let x = [[1.0], [1.0], [c], [2.0]]
    let ids = ["A", "B", "C", "T"]
    let d = Dataset::new(ids, x, [
      [0.2, 3.0],
      [1.2, 1.0],
      [1.0, 1.0],
      [7.0 * 0.1, 2.0],
    ]).unwrap()
    let e = Dataset::new(ids, x, [
      [0.21, 4.0],
      [0.63, 1.0],
      [0.62, 1.0],
      [35.0 * 0.01, 3.0],
    ]).unwrap()
    let refs = [0, 1, 2]
    for r in [d, d.select(refs).unwrap()] {
      let z = radial_refined(d, 3, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
    }
    assert_true(
      input_radial(e, 3, e.select(refs).unwrap(), VRS) is Err(Infeasible),
    )
    assert_eq(radial_refined(e, 3, e, VRS).unwrap().factor, 1.0)
  }
}

///|
test "lowering unused input cannot overturn a one-third interpolation" {
  for h in [0.25, 0.2 * 1.1] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[0.5, 4.0, 0.1], [1.1, 1.0, h], [0.7, 3.0, 1.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 2.0 / 3.0)
      near(z.weights[1], 1.0 / 3.0)
      assert_eq(z.projected_outputs, [2.0])
    }
  }
}

///|
test "a skipped conversion reading cannot be used as a binary midpoint" {
  // The second output requires at least half A. Even at equality,
  // (2.09 + 5.17) / 2 is strictly below the third output, in both
  // exact binary and shortest decimal coordinates. The inverse of
  // the third bound rounds to 0.33 but does not round-trip.
  let xs = [[1.0], [1.0], [2.0], [2.0]]
  let ys = [
    [0.19, 3.0, 2.09],
    [0.47000000000000003, 1.0, 5.17],
    [0.33, 2.0, 3.6300000000000003],
    [0.165, 2.0, 3.6300000000000003],
  ]
  let d = Dataset::new(["A", "B", "T", "U"], xs, ys).unwrap()
  let external = Dataset::new(["A", "B"], [xs[0], xs[1]], [ys[0], ys[1]]).unwrap()
  for i in [2, 3] {
    for refine in [true, false] {
      let z = evaluate(d, d, VRS, refine~, output=false)[i].unwrap()
      assert_eq(z.factor, 1.0)
      assert_eq(z.weights, [0.0, 0.0, 1.0, 0.0])
      for r in [d.select([0, 1]).unwrap(), external] {
        assert_true(
          evaluate(d, r, VRS, refine~, output=false)[i] is Err(Infeasible),
        )
      }
    }
  }
}

///|
fn check_strict_copy(
  a : Double,
  b : Double,
  t : Double,
  scale : Double,
  output : Bool,
  p~ : Double = 1.0,
  q~ : Double = 2.0,
) -> Unit raise {
  // Strict on the same side in both exact representations; a binary
  // shift can manufacture a shorter decimal center, not a new peer.
  for read in [decimal_measurement, precise] {
    let gap = read(a)
      .mul(precise(q - p))
      .add(read(b).mul(precise(p)))
      .compare(read(t).mul(precise(q)))
    assert_true(if output { gap > 0 } else { gap < 0 })
  }
  for axes in [[1.0], [1.0, scale], [scale, 1.0]] {
    let fixed = [(a, q + 1.0), (b, 1.0), (t, q + 1.0 - p)].map(fn(p) {
      let row = axes.map(fn(k) { k * p.0 })
      row.push(p.1)
      row
    })
    let ids = ["A", "B", "T"]
    let d = if output {
      Dataset::new(ids, fixed, [[2.0], [2.0], [1.0]]).unwrap()
    } else {
      Dataset::new(ids, [[1.0], [1.0], [2.0]], fixed).unwrap()
    }
    for refine in [true, false] {
      let evaluations = evaluate(d, d, VRS, output~, refine~)
      let z = evaluations[2].unwrap()
      let summary = summarize(evaluations, output~).unwrap()
      assert_eq(summary.rows[2].unit, "T")
      assert_eq(summary.rows[2].score, 1.0)
      assert_eq(summary.rows[2].rank, 1)
      assert_eq(z.factor, 1.0)
      assert_eq(z.weights, [0.0, 0.0, 1.0])
      let independent = Dataset::new(
        ["A", "B"],
        d.inputs()[:2].to_owned(),
        d.outputs()[:2].to_owned(),
      ).unwrap()
      for r in [d.select([0, 1]).unwrap(), independent] {
        assert_true(evaluate(d, r, VRS, output~, refine~)[2] is Err(Infeasible))
      }
    }
    assert_true(super_efficiency(d, 2, VRS, output~) is Err(Infeasible))
    assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
    let zeros = Array::make(axes.length() + 1, 0.0)
    let gx = if output { zeros } else { [1.0] }
    let gy = if output { [1.0] } else { zeros }
    assert_eq(directional(d, 2, d, VRS, gx, gy).unwrap().distance, 0.0)
  }
}

///|
test "a half copy cannot round a displaced demand onto an exact decimal center" {
  check_strict_copy(
    3.0e-7, 9.600000000000001e-7, 6.300000000000001e-7, 0.5, false,
  )
}

///|
test "a finer product grid on a quarter copy cannot replace a strict bound" {
  check_strict_copy(0.5, 0.9400000000000001, 0.7200000000000001, 0.25, false)
}

///|
test "halving a strict input allowance preserves its measured side" {
  check_strict_copy(
    6.0e-7, 2.5999999999999997e-6, 1.5999999999999997e-6, 0.5, true,
  )
}

///|
test "rescaling two nonprimitive products cannot erase a literal midpoint" {
  let a = 5.800000000000001e-7
  let b = 7.000000000000001e-7
  let t = 6.400000000000001e-7
  assert_eq(
    decimal_measurement(a)
    .add(decimal_measurement(b))
    .compare(decimal_measurement(t).mul(precise(2.0))),
    0,
  )
  for axes in [[1.0], [1.0, 0.25], [0.25, 1.0], [1.0, 0.5], [2.0, 1.0]] {
    fn row(v : Double, y : Double) -> Array[Double] {
      let out = axes.map(fn(k) { k * v })
      out.push(y)
      out
    }
    let d = Dataset::new(["T"], [[2.0]], [row(t, 2.0)]).unwrap()
    let ab = [row(a, 3.0), row(b, 1.0)]
    for
      r in [
        Dataset::new(["A", "B"], [[1.0], [1.0]], ab).unwrap(),
        Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [
          ab[0],
          ab[1],
          row(1.0e-8, 0.01),
        ]).unwrap(),
      ] {
      for refine in [true, false] {
        let z = evaluate(d, r, VRS, output=false, refine~)[0].unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[0], 0.5)
        assert_eq(z.weights[1], 0.5)
        if r.size() == 3 {
          assert_eq(z.weights[2], 0.0)
        }
      }
    }
  }
}

///|
test "a binary multiple of nonprimitive counts preserves a strict displaced center" {
  check_strict_copy(
    28.0 * 0.00001,
    52.0 * 0.00001,
    0.0004000000000000001,
    2.0,
    false,
  )
}

///|
test "a proportional mixed input cannot make the one-third peer combination feasible" {
  // The other input requires B >= 1/3. At that weight the first input
  // already exceeds the allowance in both exact representations.
  check_strict_copy(0.0003, 0.0011400000000000002, 0.00058, 0.5, true, q=3.0)
}

///|
test "a binary subdivision cannot relax the quarter or three-fifths supply bound" {
  check_strict_copy(2.0e-6, 7.4e-5, 1.9999999999999998e-5, 0.125, true, q=4.0)
  check_strict_copy(
    1.8e-5,
    8.8e-5,
    5.9999999999999995e-5,
    0.5,
    true,
    p=3.0,
    q=5.0,
  )
}

///|
test "a proportional output cannot lower a strict noncentral demand" {
  check_strict_copy(
    1.9999999999999998e-5,
    0.00013,
    8.6e-5,
    0.25,
    false,
    p=3.0,
    q=5.0,
  )
  check_strict_copy(
    0.0003,
    0.014700000000000001,
    0.009300000000000001,
    0.125,
    false,
    p=5.0,
    q=8.0,
  )
}

///|
test "multiplying a limit cannot release an independently observed decimal unit" {
  check_strict_copy(
    0.0001,
    0.00135,
    0.0006000000000000001,
    2.0,
    false,
    p=2.0,
    q=5.0,
  )
  check_strict_copy(0.05, 1.05, 0.30000000000000004, 4.0, false, q=4.0)
}

///|
test "a full product grid certifies a third even with the same literal residual" {
  let u = 0.0001
  let hi = 13.0 * u
  let t = 5.0 * u
  let residual = decimal_measurement(u)
    .mul(precise(2.0))
    .add(decimal_measurement(hi))
    .sub(decimal_measurement(t).mul(precise(3.0)))
  assert_eq(residual.compare(decimal_measurement(2.0e-19)), 0)
  for axes in [[1.0], [1.0, 0.5], [0.5, 1.0], [2.0, 1.0], [1.0, 2.0]] {
    let xs = [(u, 4.0), (hi, 1.0), (t, 3.0)].map(fn(v) {
      let row = axes.map(fn(k) { v.0 * k })
      row.push(v.1)
      row
    })
    let d = Dataset::new(["A", "B", "T"], xs, [[2.0], [2.0], [1.0]]).unwrap()
    let ab = Dataset::new(["A", "B"], xs[:2].to_owned(), [[2.0], [2.0]]).unwrap()
    for refine in [true, false] {
      let z = evaluate(d, d, VRS, output=true, refine~)
      assert_eq(z[2].unwrap().factor, 2.0)
      let row = summarize(z, output=true).unwrap().rows[2]
      assert_eq(row.score, 0.5)
      assert_eq(row.rank, 3)
      for r in [ab, d.select([0, 1]).unwrap()] {
        let peer = evaluate(d, r, VRS, output=true, refine~)[2].unwrap()
        assert_eq(peer.factor, 2.0)
        assert_eq(peer.weights, [2.0 / 3.0, 1.0 / 3.0])
      }
    }
  }
}

///|
test "an unmarked primitive grid made by a shift does not move a three-quarter cut" {
  check_strict_copy(
    0.00012,
    0.0014000000000000002,
    0.00108,
    0.25,
    true,
    p=3.0,
    q=4.0,
  )
}

///|
test "one adjacent allowance really crosses the strict one-third boundary" {
  let t = 0.00058
  for axes in [[1.0], [1.0, 0.5], [0.5, 1.0], [0.5, 0.25, 1.0], [2.0, 1.0, 0.5]] {
    for shift in [-1L, 0L, 1L] {
      let bound = (t.reinterpret_as_int64() + shift).reinterpret_as_double()
      let xs = [(0.0003, 4.0), (0.0011400000000000002, 1.0), (bound, 3.0)].map(fn(
        v,
      ) {
        let row = axes.map(fn(k) { v.0 * k })
        row.push(v.1)
        row
      })
      let d = Dataset::new(["A", "B", "T"], xs, [[2.0], [2.0], [1.0]]).unwrap()
      for refine in [true, false] {
        let z = evaluate(d, d, VRS, output=true, refine~)[2].unwrap()
        assert_eq(z.factor, if shift > 0L { 2.0 } else { 1.0 })
      }
    }
  }
}

///|
test "a loose copy keeps the noncentral cut of the binding coordinate" {
  for
    (a, b, t, k, output, p, q) in [
      (2.8, 12.600000000000001, 11.200000000000001, 0.5, true, 6.0, 7.0),
      (
        0.0034, 0.017400000000000002, 0.011800000000000001, 0.125, false, 3.0, 5.0,
      ),
      (
        0.004200000000000001, 0.009000000000000001, 0.007800000000000001, 0.25, false,
        3.0, 4.0,
      ),
      (2.0e-5, 0.0008600000000000001, 0.00074, 0.5, true, 6.0, 7.0),
      // An unmarked partial grid still has just one independent
      // trade-off when a rescaled copy of its budget is relaxed.
      (0.41000000000000003, 1.66, 0.66, 16.0, true, 1.0, 5.0),
      (0.6, 8.200000000000001, 2.5, 0.125, true, 1.0, 4.0),
      (1.9e-5, 0.00017999999999999998, 0.000157, 2.0, false, 6.0, 7.0),
      (5.0e-6, 0.00015999999999999999, 6.7e-5, 0.5, false, 2.0, 5.0),
    ] {
    let expected = if output { 2.0 } else { 0.5 }
    for relaxed in [-1, 0, 1] {
      for axes in [[1.0, k], [k, 1.0]] {
        let fixed = [(a, q + 1.0), (b, 1.0), (t, q + 1.0 - p)].mapi(fn(i, z) {
          let row = axes.mapi(fn(j, u) {
            let x = z.0 * u
            if i == 2 && j == relaxed {
              x * (if output { 1.25 } else { 0.75 })
            } else {
              x
            }
          })
          row.push(z.1)
          row
        })
        let ids = ["A", "B", "T"]
        let d = if output {
          Dataset::new(ids, fixed, [[2.0], [2.0], [1.0]]).unwrap()
        } else {
          Dataset::new(ids, [[1.0], [1.0], [2.0]], fixed).unwrap()
        }
        let ab = Dataset::new(
          ["A", "B"],
          d.inputs()[:2].to_owned(),
          d.outputs()[:2].to_owned(),
        ).unwrap()
        for refine in [false, true] {
          assert_eq(
            evaluate(d, d, VRS, output~, refine~)[2].unwrap().factor,
            expected,
          )
          let peer = evaluate(d, ab, VRS, output~, refine~)[2].unwrap()
          assert_eq(peer.factor, expected)
          near(peer.weights[0], (q - p) / q)
          near(peer.weights[1], p / q)
        }
      }
    }
  }
}

///|
test "a converted partial grid cannot erase a feasible three-quarter plan" {
  // B = 0.75000000000000008 gives strictly positive slack in every
  // input, both as shortest decimals and as exact binary64 values.
  let a = [0.55, 4.4, 5.0]
  let b = [1.75, 14.0, 1.0]
  let w = precise(75.0)
    .div(precise(100.0))
    .add(precise(8.0).div(precise(1.0e17)))
  for cap in [11.600000000000001, 11.600000000000003, 16.0] {
    let t = [1.4500000000000002, cap, 1.9999999999999998]
    for read in [precise, decimal_measurement] {
      for j, limit in t {
        let used = read(a[j]).mul(precise(1.0).sub(w)).add(read(b[j]).mul(w))
        assert_true(used.compare(read(limit)) < 0)
      }
    }
    for c in [[0.6, 4.8, 5.0], [0.740182, 5.921456, 5.0]] {
      let d = Dataset::new(["A", "B", "C", "T"], [a, b, c, t], [
        [2.0],
        [2.0],
        [2.0],
        [1.0],
      ]).unwrap()
      let abc = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [2.0]]).unwrap()
      // An actual tightening on the binding side must still fail.
      let tight = Dataset::new(["T"], [[1.4499999999999997, cap, t[2]]], [[1.0]]).unwrap()
      assert_true(output_radial(tight, 0, abc, VRS) is Err(Infeasible))
      for r in [abc, d, d.select([1, 0, 2]).unwrap()] {
        for refine in [true, false] {
          let result = evaluate(d, r, VRS, output=true, refine~)[3].unwrap()
          assert_eq(result.factor, 2.0)
          near(result.weights[2], 0.0)
        }
      }
      assert_eq(super_efficiency(d, 3, VRS, output=true).unwrap().factor, 2.0)
      assert_eq(
        directional(d, 3, abc, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      assert_true(additive(d, 3, abc, VRS).unwrap().normalized_gain > 0.0)
    }
  }
}

///|
test "relaxing one reversible budget keeps the source spelling on a restricted face" {
  let r = Dataset::new(
    ["A", "B", "C"],
    [
      [0.15, 0.0375, 5.0, 9.0],
      [3.95, 0.9875, 1.0, 1.0],
      [0.05, 0.0125, 6.0, 3.0],
    ],
    [[2.0], [2.0], [3.0]],
  ).unwrap()
  for v in [0.5125000000000001, 1.0250000000000001] {
    let t = Dataset::new(
      ["T"],
      [[2.0500000000000003, v, 2.9999999999999996, 5.0]],
      [[1.0]],
    ).unwrap()
    near(output_radial(t, 0, r, VRS).unwrap().factor, 2.0)
  }
}

///|
test "eliminating a zero-gap row retains reversible measurement evidence" {
  // A and B meet all three budgets at exactly the same share. R differs
  // from T only on the first budget and is strictly dominated by T.
  for
    (output, a, b, t, r, share) in [
      (
        true,
        [2.4000000000000004, 5.0, 1.9200000000000004],
        [10.4, 1.0, 8.32],
        [6.4, 3.0, 5.12],
        [12.8, 3.0, 5.12],
        0.5,
      ),
      (
        true,
        [0.0011, 3.0, 0.00165],
        [0.0029000000000000002, 1.0, 0.004350000000000001],
        [0.002, 2.0, 0.003],
        [0.004, 2.0, 0.003],
        0.5,
      ),
      (
        false,
        [2.2e-5, 5.0, 0.00021999999999999998],
        [8.999999999999999e-5, 1.0, 0.0009],
        [3.9e-5, 4.0, 0.00039],
        [1.95e-5, 4.0, 0.00039],
        0.25,
      ),
    ] {
    for reverse in [true, false] {
      let side = [a, b, t, r].map(fn(row) {
        if reverse {
          [row[2], row[1], row[0]]
        } else {
          row
        }
      })
      let ids = ["A", "B", "T", "R"]
      let d = if output {
        Dataset::new(ids, side, [[2.0], [2.0], [1.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [2.0], [2.0]], side).unwrap()
      }
      let small = Dataset::new(
        ids[:3].to_owned(),
        d.inputs()[:3].to_owned(),
        d.outputs()[:3].to_owned(),
      ).unwrap()
      for panel in [small, d] {
        for refine in [true, false] {
          let z = evaluate(panel, panel, VRS, output~, refine~)[2].unwrap()
          assert_eq(z.factor, if output { 2.0 } else { 0.5 })
          near(z.weights[1], share)
          if panel.size() == 4 {
            assert_eq(z.weights[3], 0.0)
          }
        }
      }
    }
  }
}

///|
test "a literal rescaling cannot reverse a strict eleven-twelfths section" {
  let a = 0.36
  let b = 0.48000000000000004
  let t = 0.47000000000000003
  check_strict_copy(a, b, t, 2.0, true, p=11.0, q=12.0)
  for cap in [2.0 * t, 0.9400000000000002, 1.175, 3.6] {
    let r = Dataset::new(
      ["A", "B", "C", "E"],
      [
        [a, 22.0, 2.0 * a],
        [b, 10.0, 2.0 * b],
        [t, 11.0, 2.0 * t],
        [0.9, 100.0, 1.8],
      ],
      [[2.0], [2.0], [1.0], [1.0]],
    ).unwrap()
    let d = Dataset::new(["T"], [[t, 11.0, cap]], [[1.0]]).unwrap()
    assert_eq(output_radial(d, 0, r, VRS).unwrap().factor, 1.0)
  }
}

///|
test "a slack copy cannot break a fifth or a tenth on a mixed grid" {
  for output in [true, false] {
    let fixed = if output {
      [
        [0.7, 6.0, 1.4],
        [1.7000000000000002, 1.0, 3.4000000000000004],
        [0.9, 5.0, 1.8],
        [0.9, 5.0, 2.0],
      ]
    } else {
      [
        [5.0e-6, 11.0, 1.0e-5],
        [1.4999999999999999e-5, 1.0, 2.9999999999999997e-5],
        [6.0e-6, 10.0, 1.2e-5],
        [6.0e-6, 10.0, 1.1e-5],
      ]
    }
    let ids = ["A", "B", "C", "D"]
    let d = if output {
      Dataset::new(ids, fixed, [[2.0], [2.0], [1.0], [1.0]]).unwrap()
    } else {
      Dataset::new(ids, [[1.0], [1.0], [2.0], [2.0]], fixed).unwrap()
    }
    for peers in [d, d.select([0, 1]).unwrap()] {
      for i in [2, 3] {
        let z = radial_refined(d, i, peers, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        near(z.weights[1], if output { 0.2 } else { 0.1 })
      }
    }
  }
}

///|
test "a dead constraint does not vote on the units of an active section" {
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [
      [0.0003, 12.0, 1.0, 0.0029999999999999996],
      [0.0012000000000000001, 3.0, 1.0, 0.012],
      [0.0008, 7.0, 1.0, 0.008],
      [0.00030000000000000003, 12.0, 3.0, 0.003],
    ],
    [[2.0], [2.0], [1.0], [0.3]],
  ).unwrap()
  // A and B mix at 4:5. No peer can supply more than two units;
  // this plan attains both that bound and the smallest third input.
  for cap in [1.0, 1.25, 2.0, 2.9999999999999996, 3.0, 4.0] {
    let d = Dataset::new(["T"], [[0.0008, 7.0, cap, 0.008]], [[1.0]]).unwrap()
    for panel in [r, r.select([3, 1, 0, 2]).unwrap()] {
      for refine in [false, true] {
        let z = evaluate(d, panel, VRS, output=true, refine~)[0].unwrap()
        assert_eq(z.factor, 2.0)
        near(z.weights[1], 5.0 / 9.0)
      }
      near(
        directional(d, 0, panel, VRS, [0.0, 0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a neighboring looser cap preserves the mixed decimal center" {
  let r = Dataset::new(["A", "B"], [[1.2, 3.0], [5.800000000000001, 1.0]], [
    [2.0],
    [2.0],
  ]).unwrap()
  let strict = Dataset::new(["S"], [[3.4999999999999996, 2.0]], [[1.0]]).unwrap()
  assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
  for cap in [3.5, 3.5000000000000004, 3.500000000000001] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[1.2, 3.0], [5.800000000000001, 1.0], [cap, 2.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for reference in [d, r] {
      for refine in [true, false] {
        let z = evaluate(d, reference, VRS, output=true, refine~)[2].unwrap()
        near(z.factor, 2.0)
        near(z.weights[1], 0.5)
      }
      near(
        directional(d, 2, reference, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      near(
        additive(d, 2, reference, VRS).unwrap().target.projected_outputs[0],
        2.0,
      )
    }
  }
}

///|
test "a rounded central quotient cannot displace an observed literal marker" {
  check_strict_copy(
    0.001, 0.026999999999999996, 0.013999999999999997, 4.0, true,
  )
  let r = Dataset::new(
    ["A", "B"],
    [[0.001, 3.0, 0.004], [0.026999999999999996, 1.0, 0.10799999999999998]],
    [[2.0], [2.0]],
  ).unwrap()
  let d = Dataset::new(["T"], [[0.013999999999999997, 2.0, 10.0]], [[1.0]]).unwrap()
  assert_true(radial_refined(d, 0, r, VRS, output=true) is Err(Infeasible))
}

///|
test "a doubled column cannot displace an exact whole decimal unit" {
  // The observed decimal unit is 10/10000. Mixed ticks 9 and 17
  // give 10 with seven parts A and one part B.
  for k in [0.5, 1.0, 2.0, 4.0] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [
        [0.0009000000000000001, 9.0, 0.0009000000000000001 * k],
        [0.0017, 1.0, 0.0017 * k],
        [0.001, 8.0, 0.001 * k],
      ],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[1], 0.125)
      near(
        directional(d, 2, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a frontier endpoint at ten ticks does not conceal a complete finer product grid" {
  // A and B attain both output bounds at exactly 29/60 and 31/60.
  // The lower endpoint also spells a coarser unit, but 41 is not a multiple of ten.
  let s = 0.01
  let y = 41.0 * s
  let a = [10.0 * s, 61.0]
  let b = [70.0 * s, 1.0]
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [a, b, [y, 30.0]]).unwrap()
  for peers in [r, d] {
    let z = radial_refined(d, 2, peers, VRS).unwrap()
    near(z.factor, 0.5)
    near(z.weights[1], 31.0 / 60.0)
    near(additive(d, 2, peers, VRS).unwrap().normalized_gain, 0.5)
    near(
      directional(d, 2, peers, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
  near(scale_efficiency(d, 2).unwrap().vrs_efficiency, 0.5)
  let tighter = (y.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let t = Dataset::new(["T", "S"], [[2.0], [2.0]], [
    [0.41, 30.0],
    [tighter, 30.0],
  ]).unwrap()
  near(input_radial(t, 0, r, VRS).unwrap().factor, 0.5)
  assert_true(input_radial(t, 1, r, VRS) is Err(Infeasible))
}

///|
test "an exact binary subdivision of a decimal column cannot relax its binding share" {
  // A share of B above 19/20 is incompatible with both the original
  // decimal limit and its exact eighth, even with a looser duplicate.
  for x in [1.9999999999999998, 2.0] {
    for
      (a, b, t) in [
        ([1.0e-7, 21.0], [2.1e-6, 1.0], [2.0e-6, x]),
        ([1.25e-8, 21.0], [2.625e-7, 1.0], [2.5e-7, x]),
        ([1.0e-7, 21.0, 1.25e-8], [2.1e-6, 1.0, 2.625e-7], [2.0e-6, x, 2.5e-7]),
        ([1.25e-8, 21.0, 1.0e-7], [2.625e-7, 1.0, 2.1e-6], [2.5e-7, x, 2.0e-6]),
        (
          [1.0e-7, 21.0, 1.25e-8],
          [2.1e-6, 1.0, 2.625e-7],
          [2.0e-6, x, 2.5000000000000004e-7],
        ),
        ([1.0e-7, 21.0, 1.25e-8], [2.1e-6, 1.0, 2.625e-7], [2.1e-6, x, 2.5e-7]),
      ] {
      let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
      let d = Dataset::new(["T"], [t], [[1.0]]).unwrap()
      let z = radial_refined(d, 0, r, VRS, output=true)
      if x < 2.0 {
        assert_true(z is Err(Infeasible))
      } else {
        near(z.unwrap().factor, 2.0)
        near(z.unwrap().weights[1], 0.95)
      }
    }
  }
}

///|
test "a primitive product bracket can resolve more than one decimal subdivision" {
  // Reading 100 is also the observed unit 0.001. Both 781 and 1800
  // need multiplication at the common 10^-5 resolution.
  let s = 1.0e-5
  let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
    [100.0 * s, 1701.0],
    [1800.0 * s, 1.0],
    [781.0 * s, 1020.0],
  ]).unwrap()
  for r in [d, d.select([0, 1]).unwrap()] {
    let z = radial_refined(d, 2, r, VRS).unwrap()
    near(z.factor, 0.5)
    near(z.weights[1], 681.0 / 1700.0)
  }
}

///|
fn check_relaxed_conversion(
  a : Array[Double],
  b : Array[Double],
  t : Array[Double],
  share : Double,
) -> Unit raise {
  let u = t.copy()
  u[2] = (u[2].reinterpret_as_int64() + 1L).reinterpret_as_double()
  let d = Dataset::new(["A", "B", "T", "U"], [a, b, t, u], [
    [2.0],
    [2.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for r in [d, d.select([0, 1]).unwrap()] {
    for refine in [false, true] {
      let results = evaluate(d, r, VRS, output=true, refine~)
      for i in [2, 3] {
        let z = results[i].unwrap()
        near(z.factor, 2.0)
        near(z.weights[1], share)
      }
    }
    for i in [2, 3] {
      near(additive(d, i, r, VRS).unwrap().normalized_gain, 1.0)
      near(
        directional(d, i, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "a looser decimal cap must not import less precise reference prices" {
  check_relaxed_conversion(
    [3.0e-7, 5.0, 3.6e-6],
    [5.500000000000001e-6, 1.0, 6.6e-5],
    [1.6e-6, 4.0, 1.92e-5],
    0.25,
  )
}

///|
test "a looser product cap keeps the reversible two-thirds share" {
  check_relaxed_conversion(
    [4.0e-7, 4.0, 8.0e-8],
    [2.5e-6, 1.0, 5.000000000000001e-7],
    [1.8e-6, 2.0, 3.6e-7],
    2.0 / 3.0,
  )
}

///|
test "a decimal fifth retains the binding grid when division skips a tick" {
  check_relaxed_conversion(
    [5.0e-5, 8.0, 1.0e-5],
    [0.00012000000000000002, 1.0, 2.4000000000000004e-5],
    [0.00011, 2.0, 2.2e-5],
    6.0 / 7.0,
  )
}

///|
test "a side-dominated price must not change the two other peers after selection" {
  // A and B have the same input in two units. C is expensive on both
  // axes but produces more, so it remains in the optimization.
  let a = [0.3, 2.0, 0.6]
  let b = [0.7000000000000001, 1.0, 1.4000000000000001]
  let c = [2.0, 2.0, 2.0]
  let t = [0.5, 1.5, 1.0]
  let r = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [3.0]]).unwrap()
  let d = Dataset::new(["A", "B", "C", "T"], [a, b, c, t], [
    [2.0],
    [2.0],
    [3.0],
    [1.0],
  ]).unwrap()
  let one = Dataset::new(["T"], [t], [[1.0]]).unwrap()
  for peers in [r.select([0, 1]).unwrap(), r, d.select([0, 1, 3]).unwrap(), d] {
    let z = output_radial(one, 0, peers, VRS).unwrap()
    near(z.factor, 2.0)
    near(z.weights[0], 0.5)
    near(z.weights[1], 0.5)
    near(radial_refined(d, 3, peers, VRS, output=true).unwrap().factor, 2.0)
    near(additive(d, 3, peers, VRS).unwrap().normalized_gain, 1.0)
    near(
      directional(d, 3, peers, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let s = sensitivity(d, 3, d, VRS, output=true).unwrap()
  near(s.baseline.factor, 2.0)
  for e in s.exclusions {
    if e.excluded == "C" {
      near(e.result.unwrap().factor, 2.0)
    }
  }
  // C retains its actual third cost, not twice its first cost.
  near(output_radial(d, 2, d, VRS).unwrap().factor, 1.0)
}

///|
test "lowering one output cannot lose an exact two-thirds trade on another" {
  // In the third column the binary interpolation is exact and all three
  // readings are products of a common unit. The second caps B at 2/3.
  let a = [0.007, 4.0, 0.0028000000000000004]
  let b = [0.022, 1.0, 0.0088]
  let t = [0.017, 2.0, 0.0068000000000000005]
  let u = [0.0085, 2.0, t[2]]
  let d = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    a, b, t, u,
  ]).unwrap()
  for peers in [d, d.select([0, 1]).unwrap()] {
    for i in [2, 3] {
      let z = radial_refined(d, i, peers, VRS).unwrap()
      near(z.factor, 0.5)
      near(z.weights[1], 2.0 / 3.0)
      near(
        directional(d, i, peers, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
        0.5,
      )
    }
  }
}

///|
test "a reactivated peer keeps its own price outside the proportional frontier" {
  let t = Dataset::new(["T"], [[2.0, 4.0, 4.0]], [[1.0]]).unwrap()
  for price in [3.0, 5.0] {
    let d = Dataset::new(
      ["A", "B", "C"],
      [[1.0, 3.0, 2.0], [3.0, 1.0, 6.0], [2.0, 4.0, price]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    let r = d.select([2]).unwrap()
    let result = output_radial(t, 0, r, VRS)
    if price > 4.0 {
      assert_true(result is Err(Infeasible))
    } else {
      near(result.unwrap().factor, 1.0)
      near(result.unwrap().input_slacks[2], 1.0)
    }
  }
}

///|
fn check_relaxed_midpoint(xs : Array[Array[Double]]) -> Unit raise {
  let d = Dataset::new(["A", "B", "C", "D"], xs, [[2.0], [2.0], [1.0], [1.0]]).unwrap()
  let ab = Dataset::new(["A", "B"], [xs[0], xs[1]], [[2.0], [2.0]]).unwrap()
  let dx = Array::make(xs[0].length(), 0.0)
  for r in [ab, d.select([0, 1]).unwrap(), d] {
    for i in [2, 3] {
      let z = output_radial(d, i, r, VRS).unwrap()
      near(z.factor, 2.0)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(radial_refined(d, i, r, VRS, output=true).unwrap().factor, 2.0)
      near(additive(d, i, r, VRS).unwrap().normalized_gain, 1.0)
      near(directional(d, i, r, VRS, dx, [1.0]).unwrap().distance, 1.0)
    }
  }
  let scores = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap()
  assert_eq(scores.rows[2].rank, scores.rows[3].rank)
}

///|
test "the exact midpoint retains a complete product grid one reading inside the cap" {
  // A, B, C are products of 1e-5; D relaxes C to the binary midpoint.
  check_relaxed_midpoint([
    [0.0007000000000000001, 3.0],
    [0.0023000000000000004, 1.0],
    [0.0015, 2.0],
    [0.0015000000000000002, 2.0],
  ])
}

///|
test "relaxing a copy does not invalidate the other copy's half share" {
  check_relaxed_midpoint([
    [1.2e-6, 3.0, 4.8e-6],
    [2.5999999999999997e-6, 1.0, 1.0399999999999999e-5],
    [1.8999999999999998e-6, 2.0, 7.599999999999999e-6],
    [1.9e-6, 2.0, 7.599999999999999e-6],
  ])
}

///|
test "a convexly dominated peer cannot erase a supported product trade" {
  // At the fixed second budget 1/5 A + 4/5 B exhausts both other
  // budgets. H cannot participate but is not dominated by a single row.
  let r = Dataset::new(
    ["A", "B", "H"],
    [
      [0.7, 6.0, 5.6],
      [1.2000000000000002, 1.0, 9.600000000000001],
      [1.15, 2.2, 9.3],
    ],
    [[2.0], [2.0], [1.0]],
  ).unwrap()
  let d = Dataset::new(["T"], [[1.1, 2.0, 8.8]], [[1.0]]).unwrap()
  for peers in [r, r.select([0, 1]).unwrap()] {
    let z = output_radial(d, 0, peers, VRS).unwrap()
    near(z.factor, 2.0)
    near(z.weights[0], 0.2)
    near(z.weights[1], 0.8)
    near(radial_refined(d, 0, peers, VRS, output=true).unwrap().factor, 2.0)
    near(additive(d, 0, peers, VRS).unwrap().normalized_gain, 1.0)
    near(
      directional(d, 0, peers, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
}

///|
test "slack on a reversible product column keeps the original share" {
  // Each third coordinate is a unit conversion of the first one.
  // The middle coordinate fixes the opposite bound on the share of B.
  for
    (output, step, lo, hi, units, den, num) in [
      (false, 0.1, 20, 35, 1.5, 5, 3),
      (false, 0.1, 5, 91, 10.0, 2, 1),
      (true, 1.0e-6, 58, 104, 6.0, 2, 1),
      (false, 0.0001, 15, 47, 10.0, 2, 1),
      (false, 0.1, 1, 13, 0.01, 2, 1),
    ] {
    let a = lo.to_double() * step
    let b = hi.to_double() * step
    let t = (lo + (hi - lo) * num / den).to_double() * step
    let loose = t * (if output { 1.5 } else { 0.5 })
    let rows = [
      [a, (den + 1).to_double(), a * units],
      [b, 1.0, b * units],
      [t, (den + 1 - num).to_double(), t * units],
      [loose, (den + 1 - num).to_double(), t * units],
    ]
    let d = if output {
      Dataset::new(["A", "B", "T", "U"], rows, [[2.0], [2.0], [1.0], [1.0]]).unwrap()
    } else {
      Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], rows).unwrap()
    }
    for reference in [d, d.select([0, 1]).unwrap()] {
      for i in [2, 3] {
        let z = radial_refined(d, i, reference, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        near(z.weights[1], num.to_double() / den.to_double())
      }
    }
  }
}

///|
test "loosening an observed converted tick by one ulp preserves feasibility" {
  for
    (a, b, t, share) in [
      (
        [0.125, 11.0, 0.5],
        [0.375, 1.0, 1.5],
        [0.17500000000000002, 9.0, 0.7000000000000001],
        1.0 / 5.0,
      ),
      (
        [0.5, 33.0, 0.1],
        [3.7, 1.0, 0.74],
        [0.6, 32.0, 0.12000000000000002],
        1.0 / 32.0,
      ),
      (
        [1.0e-6, 12.0, 1.0e-7],
        [2.1e-6, 1.0, 2.1e-7],
        [1.2000000000000002e-6, 10.0, 1.2000000000000002e-7],
        2.0 / 11.0,
      ),
      (
        [0.00019, 48.0, 0.0019],
        [0.00066, 1.0, 0.0066],
        [0.00042000000000000007, 25.0, 0.004200000000000001],
        23.0 / 47.0,
      ),
    ] {
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
    let u = t.copy()
    u[2] = (u[2].reinterpret_as_int64() - 1L).reinterpret_as_double()
    let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
    for i in [0, 1] {
      let z = radial_refined(d, i, r, VRS, output=false).unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[1], share)
    }
  }
}

///|
test "a standalone fractional budget can independently witness a converted tick" {
  // Only the looser limit is present. The observed fractional allowance
  // and the implied tick round-trip in both directions. No other target
  // or extra reference row is available to supply the price.
  for
    (output, a, b, u) in [
      (
        false,
        [0.5, 3.0, 5.0],
        [9.1, 1.0, 91.0],
        [24.0 * 0.1, 2.0, 48.00000000000001],
      ),
      (
        true,
        [5.8e-5, 3.0, 0.000348],
        [0.000104, 1.0, 0.000624],
        [81.0 * 1.0e-6 * 1.5, 2.0, 0.00048599999999999994],
      ),
    ] {
    let d = if output {
      Dataset::new(["T"], [u], [[1.0]]).unwrap()
    } else {
      Dataset::new(["T"], [[2.0]], [u]).unwrap()
    }
    let r = if output {
      Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
    } else {
      Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
    }
    let z = radial_refined(d, 0, r, VRS, output~).unwrap()
    assert_eq(z.factor, if output { 2.0 } else { 0.5 })
    near(z.weights[1], 0.5)
  }
}

///|
test "relaxing a measured input retains the common product on the other axis" {
  // The first limit is relaxed in a fresh dataset. The price converted
  // to the third axis and the half share required by input 2 are fixed.
  for
    (a, b, t, m, ratio) in [
      (35.0 * 1.0e-7, 101.0 * 1.0e-7, 68.0 * 1.0e-7, 11.0, 1.25),
      (66.0 * 1.0e-6, 80.0 * 1.0e-6, 7.299999999999999e-5, 3.0, 1.5),
      (0.016, 26.0 * 0.001, 0.021, 10.0, 1.5),
    ] {
    let xs = [[a, 3.0, a * m], [b, 1.0, b * m]]
    for limit in [t, t * ratio] {
      let d = Dataset::new(["A", "B", "T"], [..xs, [limit, 2.0, t * m]], [
        [2.0],
        [2.0],
        [1.0],
      ]).unwrap()
      let z = radial_refined(d, 2, d, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[1], 0.5)
    }
  }
}

///|
test "a half copy must protect a strict third despite a finer product grid" {
  // The other input requires B >= 1/3. The original allowance is
  // below three tenths ticks; its half looks like exactly 15 hundredths.
  check_strict_copy(0.1, 0.7000000000000001, 0.3, 0.5, true, q=3.0)
}

///|
test "a half copy must not hide an observed product on a split quarter cut" {
  // Three ticks lie exactly one fourth of the way from one to nine.
  // A rounded inverse on the half copy is not a new measurement.
  for axes in [[1.0], [1.0, 0.5], [0.5, 1.0]] {
    fn row(x : Double, y : Double) -> Array[Double] {
      let values = axes.map(fn(k) { k * x })
      values.push(y)
      values
    }
    let a = row(0.1, 5.0)
    let b = row(0.9, 1.0)
    let t = row(3.0 * 0.1, 4.0)
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [a, b, t]).unwrap()
    let split = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
    let one = Dataset::new(["T"], [[2.0]], [t]).unwrap()
    for
      (data, i, r) in [
        (one, 0, split),
        (d, 2, split),
        (d, 2, d.select([0, 1]).unwrap()),
        (d, 2, d),
      ] {
      for refine in [true, false] {
        let z = evaluate(data, r, VRS, refine~)[i].unwrap()
        assert_eq(z.factor, 0.5)
        assert_eq(z.weights[0], 0.75)
        assert_eq(z.weights[1], 0.25)
      }
      assert_eq(additive(data, i, r, VRS).unwrap().normalized_gain, 0.5)
      assert_eq(
        directional(data, i, r, VRS, [1.0], Array::make(axes.length() + 1, 0.0)).unwrap().distance,
        0.5,
      )
    }
  }
}

///|
test "weak copies cannot overturn a complete product by comparing with each other" {
  // A and B use one and twelve ticks. The last input fixes B >= 3/11;
  // four ticks are exactly attainable at that share.
  for
    axes in [[1.0], [1.0, 0.5], [1.0, 0.25], [1.0, 0.5, 0.25], [0.25, 0.5, 1.0]] {
    fn fixed(n : Double, y : Double) -> Array[Double] {
      let row = axes.map(fn(k) { k * (n * 0.1) })
      row.push(y)
      row
    }
    let a = fixed(1.0, 12.0)
    let b = fixed(12.0, 1.0)
    let t = fixed(4.0, 9.0)
    let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
    let one = Dataset::new(["T"], [t], [[1.0]]).unwrap()
    let d = Dataset::new(["A", "B", "T"], [a, b, t], [[2.0], [2.0], [1.0]]).unwrap()
    for (data, i, reference) in [(one, 0, r), (d, 2, r), (d, 2, d)] {
      for refine in [true, false] {
        let z = evaluate(data, reference, VRS, output=true, refine~)[i].unwrap()
        assert_eq(z.factor, 2.0)
        assert_eq(z.weights[0], 8.0 / 11.0)
        assert_eq(z.weights[1], 3.0 / 11.0)
      }
      assert_eq(additive(data, i, reference, VRS).unwrap().normalized_gain, 1.0)
    }
  }
}

///|
test "weak copies cannot erase the strict side of an observed output grid" {
  // B <= 29/115 yields at most thirty ticks. The demand exceeds that
  // limit both on the observed grid and in the original literal values.
  let demand = 3.0000000000000004
  for read in [decimal_measurement, precise] {
    assert_true(
      read(0.1)
      .mul(precise(86.0))
      .add(read(116.0 * 0.1).mul(precise(29.0)))
      .compare(read(demand).mul(precise(115.0))) <
      0,
    )
  }
  for
    axes in [[1.0], [1.0, 0.5], [1.0, 0.25], [1.0, 0.5, 0.25], [0.25, 0.5, 1.0]] {
    fn fixed(x : Double, y : Double) -> Array[Double] {
      let row = axes.map(fn(k) { k * x })
      row.push(y)
      row
    }
    let a = fixed(0.1, 116.0)
    let b = fixed(116.0 * 0.1, 1.0)
    let t = fixed(demand, 87.0)
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
    let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [a, b, t]).unwrap()
    for refine in [true, false] {
      assert_true(evaluate(d, r, VRS, refine~)[2] is Err(Infeasible))
      let all = evaluate(d, d, VRS, refine~)
      assert_eq(all[2].unwrap().factor, 1.0)
      assert_eq(summarize(all).unwrap().rows[2].rank, 1)
    }
    assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
  }
}

///|
test "unmarked interval survives a looser input cap on a product tick" {
  // C and B bracket the cap in tenths. A is not a product tick but
  // half A and half B meet both caps and attain the maximum output.
  let a = [1.4, 3.0]
  let b = [24.0 * 0.1, 1.0]
  let c = [1.3, 4.0]
  let t = [1.9, 2.0]
  let w = [19.0 * 0.1, 2.0]
  assert_true(w[0] > t[0])
  let r = Dataset::new(["A", "B", "C"], [a, b, c], [[9.0], [9.0], [9.0]]).unwrap()
  let v = Dataset::new(["T", "W"], [t, w], [[1.0], [1.0]]).unwrap()
  let d = Dataset::new(["A", "B", "C", "T", "W"], [a, b, c, t, w], [
    [9.0],
    [9.0],
    [9.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for (data, reference, start) in [(v, r, 0), (d, r, 3), (d, d, 3)] {
    for refine in [false, true] {
      let results = evaluate(data, reference, VRS, output=true, refine~)
      for i in [start, start + 1] {
        assert_eq(results[i].unwrap().factor, 9.0)
      }
    }
    for i in [start, start + 1] {
      assert_eq(
        directional(data, i, reference, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
        8.0,
      )
      near(additive(data, i, reference, VRS).unwrap().normalized_gain, 8.0)
    }
  }
  let rows = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows
  assert_eq(rows[3].rank, 4)
  assert_eq(rows[4].rank, 4)
}

///|
test "unmarked interval survives a looser output floor on a product tick" {
  let a = [0.000019, 3.0]
  let b = [71.0 * 0.000001, 1.0]
  let c = [0.000012, 3.1]
  let t = [0.000045, 2.0]
  let w = [45.0 * 0.000001, 2.0]
  assert_true(w[0] < t[0])
  let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [1.0]], [a, b, c]).unwrap()
  let v = Dataset::new(["T", "W"], [[2.0], [2.0]], [t, w]).unwrap()
  let d = Dataset::new(
    ["A", "B", "C", "T", "W"],
    [[1.0], [1.0], [1.0], [2.0], [2.0]],
    [a, b, c, t, w],
  ).unwrap()
  for (data, reference, start) in [(v, r, 0), (d, d, 3)] {
    for refine in [false, true] {
      let results = evaluate(data, reference, VRS, refine~)
      for i in [start, start + 1] {
        assert_eq(results[i].unwrap().factor, 0.5)
      }
    }
  }
}
