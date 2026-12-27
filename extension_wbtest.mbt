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

///|
test "unrelated product witnesses cannot break a decimal output midpoint" {
  // The last output forces zero weight on D and E. A and B must each
  // supply half the mix to reach the first two output bounds.
  let d = Dataset::new(
    ["A", "B", "D", "E", "T"],
    [[1.0], [1.0], [4.0], [4.0], [2.0]],
    [
      [0.05, 3.0, 1.0],
      [0.35, 1.0, 1.0],
      [0.1, 4.0, 0.1],
      [7.0 * 0.1, 0.1, 0.1],
      [0.2, 2.0, 1.0],
    ],
  ).unwrap()
  let row = Dataset::new(["T"], [[2.0]], [[0.2, 2.0, 1.0]]).unwrap()
  let refs = d.select([0, 1, 2, 3]).unwrap()
  for t in [row, d.select([4]).unwrap()] {
    let r = radial_refined(t, 0, refs, VRS).unwrap()
    assert_eq(r.weights, [0.5, 0.5, 0.0, 0.0])
    assert_eq(r.factor, 0.5)
    assert_eq(additive(t, 0, refs, VRS).unwrap().normalized_gain, 0.5)
    assert_eq(
      directional(t, 0, refs, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
    let s = sensitivity(t, 0, refs, VRS).unwrap()
    assert_eq(s.baseline.factor, s.exclusions[2].result.unwrap().factor)
  }
  assert_eq(evaluate(d, d, VRS)[4].unwrap().factor, 0.5)
  let above = Dataset::new(["T"], [[2.0]], [[0.20000000000000004, 2.0, 1.0]]).unwrap()
  assert_true(input_radial(above, 0, refs, VRS) is Err(Infeasible))
}

///|
test "an off-grid decimal input face survives a unit rounded down" {
  let d = Dataset::new(
    ["A", "B", "D", "E", "T"],
    [
      [1.5e-6, 3.0, 1.0],
      [2.5e-6, 1.0, 1.0],
      [1.0e-6, 3.5, 2.0],
      [5.0 * 1.0e-6, 0.5, 2.0],
      [2.0e-6, 2.0, 1.0],
    ],
    [[2.0], [2.0], [0.5], [0.5], [1.0]],
  ).unwrap()
  let row = Dataset::new(["T"], [[2.0e-6, 2.0, 1.0]], [[1.0]]).unwrap()
  for refs in [d, d.select([3, 2, 1, 0]).unwrap(), d.select([0, 1]).unwrap()] {
    assert_eq(output_radial(row, 0, refs, VRS).unwrap().factor, 2.0)
    assert_eq(radial_refined(d, 4, refs, VRS, output=true).unwrap().factor, 2.0)
    assert_eq(additive(d, 4, refs, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(d, 4, refs, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let below = Dataset::new(["T"], [[1.9999999999999995e-6, 2.0, 1.0]], [[1.0]]).unwrap()
  assert_true(output_radial(below, 0, d, VRS) is Err(Infeasible))
}

///|
test "a mixed unit cannot bridge a one-ulp shortage on a second input" {
  // Every reference satisfies x1 + .001*x2 >= .092; only A and B
  // achieve equality. D and E are not dominated or individually blocked.
  let data = Dataset::new(
    ["A", "B", "D", "E", "T"],
    [
      [0.089, 3.0],
      [0.091, 1.0],
      [0.01, 110.0],
      [35.0 * 0.01, 0.5],
      [0.09, 1.9999999999999998],
    ],
    [[2.0], [2.0], [0.25], [0.25], [1.0]],
  ).unwrap()
  let refs = data.select([0, 1, 2, 3]).unwrap()
  let at = Dataset::new(["T"], [[0.09, 2.0]], [[1.0]]).unwrap()
  for mode in [VRS, NDRS] {
    let r = radial_refined(at, 0, refs, mode, output=true).unwrap()
    assert_eq(r.factor, 2.0)
    assert_eq(r.weights, [0.5, 0.5, 0.0, 0.0])
    assert_true(output_radial(data, 4, refs, mode) is Err(Infeasible))
    assert_true(additive(data, 4, refs, mode) is Err(Infeasible))
    assert_true(
      directional(data, 4, refs, mode, [0.0, 0.0], [1.0]) is Err(Infeasible),
    )
    let self_only = evaluate(data, data, mode, output=true, refine=true)[4].unwrap()
    assert_eq(self_only.factor, 1.0)
    assert_eq(self_only.weights, [0.0, 0.0, 0.0, 0.0, 1.0])
  }
}

///|
test "a mixed unit cannot erase one ulp of required output" {
  // The third output rules out D and E; the first requires at least
  // half of B, the second strictly more than half of A.
  let refs = Dataset::new(["A", "B", "D", "E"], [[1.0], [1.0], [4.0], [4.0]], [
    [6.9e-7, 3.0, 1.0],
    [7.1e-7, 1.0, 1.0],
    [1.0e-7, 4.0, 0.25],
    [13.0 * 1.0e-7, 0.5, 0.25],
  ]).unwrap()
  let at = Dataset::new(["T"], [[2.0]], [[7.0e-7, 2.0, 1.0]]).unwrap()
  let above = Dataset::new(["T"], [[2.0]], [[7.0e-7, 2.0000000000000004, 1.0]]).unwrap()
  for mode in [VRS, NIRS] {
    let r = radial_refined(at, 0, refs, mode).unwrap()
    assert_eq(r.factor, 0.5)
    assert_eq(r.weights, [0.5, 0.5, 0.0, 0.0])
    assert_true(input_radial(above, 0, refs, mode) is Err(Infeasible))
    assert_true(additive(above, 0, refs, mode) is Err(Infeasible))
    assert_true(
      directional(above, 0, refs, mode, [1.0], [0.0, 0.0, 0.0])
      is Err(Infeasible),
    )
  }
}

///|
test "both spellings of a tick stay ordered between adjacent readings" {
  // Scaling a decimal alias by the raw unit ratio alone can place it
  // *below* the preceding Double at tick 384 of the 1e-5 grid.
  for (scale, tick) in [(1.0e5, 384.0), (1.0e7, 13.0)] {
    let decimal = tick / scale
    let product = tick * (1.0 / scale)
    let lo = decimal.min(product)
    let hi = decimal.max(product)
    assert_true(lo < hi)
    let peers = [
      [(lo.reinterpret_as_int64() - 1L).reinterpret_as_double()],
      [lo],
      [hi],
      [(hi.reinterpret_as_int64() + 1L).reinterpret_as_double()],
    ]
    for input in [true, false] {
      let c = peers.map(fn(row) {
        mixed_measurement(row[0], scale, peers.map(fn(p) { p[0] }), input)
      })
      for k in 1..<c.length() {
        assert_true(c[k - 1].compare(c[k]) < 0)
      }
      assert_eq(
        c[if input { 2 } else { 1 }].compare(precise(tick).div(precise(scale))),
        0,
      )
    }
  }
}

///|
test "an incompatible coarser tick cannot veto a complete finer grid" {
  // 30 * 0.01 is 0.3, which is not 3 * 0.1. The larger unit is
  // disqualified, but every active row is still an exact 0.01 multiple.
  let ticks = [1.0, 7.0, 10.0, 21.0, 30.0, 35.0]
  let coords = ticks.map(fn(t) { [t * 0.01, 36.0 - t] })
  let names = ["one", "left", "ten", "mid", "thirty", "right"]
  let d = Dataset::new(names, coords, [[2.0], [2.0], [2.0], [1.0], [2.0], [2.0]]).unwrap()
  let p = d.select([1, 5]).unwrap()
  // With VRS, x2 forces >= 1/2 on the right and x1 forces <= 1/2.
  for panel in [d, d.select([5, 4, 2, 3, 1, 0]).unwrap()] {
    let mid = panel.select([3]).unwrap()
    let result = radial_refined(mid, 0, p, VRS, output=true).unwrap()
    assert_eq(result.factor, 2.0)
    assert_eq(result.weights, [0.5, 0.5])
    assert_eq(additive(mid, 0, p, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(mid, 0, p, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let dual = Dataset::new(
    names,
    [[1.0], [1.0], [1.0], [2.0], [1.0], [1.0]],
    coords,
  ).unwrap()
  let rev = input_radial(dual, 3, dual.select([5, 1]).unwrap(), VRS).unwrap()
  assert_eq(rev.factor, 0.5)
  assert_eq(rev.weights, [0.5, 0.5])
}

///|
test "split tables prefer a complete unit to a coarser mixed subset" {
  // All peers are exact multiples of 0.01. Although 0.1 and 7*0.1 are
  // present, their coarser grid misses the two binding observations.
  let xs = [
    [0.01, 81.0],
    [5.0 * 0.01, 75.0],
    [0.1, 71.0],
    [35.0 * 0.01, 45.0],
    [70.0 * 0.01, 10.0],
  ]
  let names = ["unit", "left", "ten", "right", "seventy"]
  let peers = Dataset::new(names, xs, [[0.25], [2.0], [0.25], [2.0], [0.25]]).unwrap()
  let target = Dataset::new(["target"], [[0.2, 60.0]], [[1.0]]).unwrap()
  // The two inputs force equal weights at the optimum. No other pair
  // has output 2; every peer satisfies 100*x1 + x2 >= 80.
  let r = radial_refined(target, 0, peers, VRS, output=true).unwrap()
  assert_eq(r.factor, 2.0)
  assert_eq(r.weights, [0.0, 0.5, 0.0, 0.5, 0.0])
  let short = Dataset::new(["short"], [[0.2, 59.99999999999999]], [[1.0]]).unwrap()
  assert_true(output_radial(short, 0, peers, VRS) is Err(Infeasible))
  // Dual case: every peer has 100*y1 + y2 <= 80.
  let ys = [[0.01, 79.0], xs[1], [0.1, 69.0], xs[3], xs[4]]
  let dual = Dataset::new(names, [[4.0], [1.0], [4.0], [1.0], [4.0]], ys).unwrap()
  let goal = Dataset::new(["goal"], [[2.0]], [[0.2, 60.0]]).unwrap()
  let result = input_radial(goal, 0, dual, VRS).unwrap()
  assert_eq(result.factor, 0.5)
  assert_eq(result.weights, r.weights)
  let high = Dataset::new(["high"], [[2.0]], [[0.2, 60.00000000000001]]).unwrap()
  assert_true(input_radial(high, 0, dual, VRS) is Err(Infeasible))
}

///|
test "a pruned unit witness must not shrink an output frontier or raise a score" {
  // D dominates C but neither is in the optimal mix. The two input
  // constraints force half of A and half of B to achieve output 2.
  let d = Dataset::new(
    ["A", "B", "C", "D", "T"],
    [[3.0 * 0.1, 3.0], [0.5, 1.0], [0.1, 6.0], [0.05, 6.0], [0.4, 2.0]],
    [[2.0], [2.0], [0.5], [0.5], [1.0]],
  ).unwrap()
  for
    peers in [
      d.select([0, 1, 2, 4]).unwrap(),
      d,
      d.select([0, 1, 3]).unwrap(),
      d.select([0, 1]).unwrap(),
    ] {
    let result = radial_refined(d, 4, peers, VRS, output=true).unwrap()
    assert_eq(result.factor, 2.0)
    assert_eq(result.weights[0], 0.5)
    assert_eq(result.weights[1], 0.5)
    assert_false(strongly_efficient(d, 4, result).unwrap())
    assert_eq(radial_refined(d, 4, peers, VRS).unwrap().output_slacks, [1.0])
    assert_eq(additive(d, 4, peers, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(d, 4, peers, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let s = sensitivity(d, 4, d, VRS, output=true).unwrap()
  assert_eq(s.baseline.factor, 2.0)
  for i in [2, 3, 4] {
    assert_eq(s.exclusions[i].result.unwrap().factor, 2.0)
  }
  assert_eq(super_efficiency(d, 4, VRS, output=true).unwrap().factor, 2.0)
  let summary = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap()
  // C uses 1/5 of A and 4/5 of D: output .8, score .625, ahead of T.
  assert_eq(summary.rows[3].unit, "C")
  assert_eq(summary.rows[3].score, 0.625)
  assert_eq(summary.rows[4].unit, "T")
  assert_eq(summary.rows[4].score, 0.5)
  assert_eq(summary.rows[4].rank, 5)
}

///|
test "external peers retain the observed unit after pruning, selection and conversion" {
  let t = Dataset::new(["T"], [[0.4, 2.0]], [[1.0]]).unwrap()
  let refs = Dataset::new(
    ["A", "B", "C", "D"],
    [[3.0 * 0.1, 3.0], [0.5, 1.0], [0.1, 6.0], [0.05, 6.0]],
    [[2.0], [2.0], [0.5], [0.5]],
  ).unwrap()
  let before = Dataset::new(
    ["A", "B", "C"],
    [[3.0 * 0.1, 3.0], [0.5, 1.0], [0.1, 6.0]],
    [[2.0], [2.0], [0.5]],
  ).unwrap()
  let below = Dataset::new(["T"], [[0.4, 1.9999999999999998]], [[1.0]]).unwrap()
  for r in [before, refs, refs.select([1, 0]).unwrap()] {
    assert_eq(output_radial(t, 0, r, VRS).unwrap().factor, 2.0)
    assert_true(output_radial(below, 0, r, VRS) is Err(Infeasible))
    let pool = pool_periods([r.rescale([8.0, 2.0], [0.5]).unwrap()], 0, 1).unwrap()
    let scaled = t.rescale([8.0, 2.0], [0.5]).unwrap()
    assert_eq(output_radial(scaled, 0, pool, VRS).unwrap().factor, 2.0)
  }
}

///|
test "a dominated output tick still defines an input contraction" {
  let u = 0.1
  let t = Dataset::new(["T"], [[2.0]], [[3.0 * u, 2.0]]).unwrap()
  let refs = Dataset::new(["A", "B", "C", "D"], [[1.0], [1.0], [2.0], [2.0]], [
    [2.0 * u, 3.0],
    [4.0 * u, 1.0],
    [u, 3.5],
    [1.5 * u, 3.5],
  ]).unwrap()
  for
    r in [
      refs,
      refs.select([0, 1, 2]).unwrap(),
      refs.select([0, 1, 3]).unwrap(),
    ] {
    let a = radial_refined(t, 0, r, VRS).unwrap()
    assert_eq(a.factor, 0.5)
    assert_eq(a.weights[0], 0.5)
    assert_eq(a.weights[1], 0.5)
    assert_eq(additive(t, 0, r, VRS).unwrap().normalized_gain, 0.5)
    assert_eq(
      directional(t, 0, r, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
}

///|
test "a product spelling of the target cannot displace an off-grid face" {
  // In VRS and NDRS the last input forces C and D to zero. The first
  // input at A/2+B/2 is .300000000000000035, below T by 5e-18.
  let xs = [
    [0.15, 3.0, 1.0],
    [0.45000000000000007, 1.0, 1.0],
    [0.4, 0.5, 2.0],
    [0.1, 4.0, 2.0],
    [0.30000000000000004, 2.0, 1.0],
  ]
  let ys = [[2.0], [2.0], [0.25], [0.25], [1.0]]
  let d = Dataset::new(["A", "B", "C", "D", "T"], xs, ys).unwrap()
  let peers = d.select([0, 1, 2, 3]).unwrap()
  let row = d.select([4]).unwrap()
  let known = Dataset::new(["T", "C", "D"], [xs[4], xs[2], xs[3]], [
    ys[4],
    ys[2],
    ys[3],
  ]).unwrap()
  let below = Dataset::new(["below"], [[0.3, 2.0, 1.0]], [[1.0]]).unwrap()
  for mode in [VRS, NDRS] {
    for t in [row, known] {
      let r = radial_refined(t, 0, peers, mode, output=true).unwrap()
      assert_eq(r.factor, 2.0)
      assert_eq(r.weights, [0.5, 0.5, 0.0, 0.0])
      assert_eq(r.projected_outputs, [2.0])
      assert_eq(additive(t, 0, peers, mode).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(t, 0, peers, mode, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      let s = sensitivity(t, 0, peers, mode, output=true).unwrap()
      assert_eq(s.baseline.factor, 2.0)
      for k in [2, 3] {
        assert_eq(s.exclusions[k].result.unwrap().factor, 2.0)
      }
    }
    assert_true(output_radial(below, 0, peers, mode) is Err(Infeasible))
    assert_eq(super_efficiency(d, 4, mode, output=true).unwrap().factor, 2.0)
    let batch = evaluate(d, d, mode, output=true, refine=true)
    assert_eq(batch[4].unwrap().factor, 2.0)
    let summary = summarize(batch, output=true).unwrap()
    assert_eq(summary.failures, 0)
    let t = summary.rows.filter(fn(r) { r.unit == "T" })[0]
    assert_eq(t.score, 0.5)
    assert_true(t.rank > 1)
  }
}

///|
test "a product target cannot relax a decimal output requirement" {
  // The dual of the blocked-row example: the midpoint misses the
  // required output by 5e-18. The next larger B makes it attainable.
  let row = Dataset::new(["T"], [[2.0]], [[0.30000000000000004, 2.0, 1.0]]).unwrap()
  for b in [0.45000000000000007, 0.4500000000000001] {
    let peers = Dataset::new(
      ["A", "B", "C", "D"],
      [[1.0], [1.0], [4.0], [4.0]],
      [[0.15, 3.0, 1.0], [b, 1.0, 1.0], [0.4, 0.5, 0.25], [0.1, 4.0, 0.25]],
    ).unwrap()
    for mode in [VRS, NIRS] {
      if b == 0.45000000000000007 {
        assert_true(input_radial(row, 0, peers, mode) is Err(Infeasible))
        assert_true(additive(row, 0, peers, mode) is Err(Infeasible))
        assert_true(
          directional(row, 0, peers, mode, [1.0], [0.0, 0.0, 0.0])
          is Err(Infeasible),
        )
      } else {
        let r = radial_refined(row, 0, peers, mode).unwrap()
        assert_eq(r.factor, 0.5)
        assert_eq(r.weights, [0.5, 0.5, 0.0, 0.0])
      }
    }
  }
}

///|
test "partial nested grids retain the binding unit and external ranks" {
  let targets = Dataset::new(
    ["T", "U"],
    [[0.2, 60.0, 1.0], [0.05, 75.0, 1.0]],
    [[1.0], [1.1]],
  ).unwrap()
  let short = Dataset::new(["short"], [[0.2, 59.99999999999999, 1.0]], [[1.0]]).unwrap()
  // F is either blocked by x3 or strictly above 100*x1 + x2 = 80.
  // Extra copies of the coarse witness must not get extra votes.
  for f in [[0.005, 1.0, 2.0], [0.005, 100.0, 1.0]] {
    let d = Dataset::new(
      ["one", "A", "ten", "B", "large", "F", "dup1", "dup2", "dup3"],
      [
        [0.01, 81.0, 1.0],
        [0.05, 75.0, 1.0],
        [0.1, 71.0, 1.0],
        [35.0 * 0.01, 45.0, 1.0],
        [70.0 * 0.01, 10.0, 1.0],
        f,
        [0.1, 71.0, 1.0],
        [0.1, 71.0, 1.0],
        [0.1, 71.0, 1.0],
      ],
      [[0.25], [2.0], [0.25], [2.0], [0.25], [0.25], [0.25], [0.25], [0.25]],
    ).unwrap()
    for
      peers in [
        d.select([0, 1, 2, 3, 4]).unwrap(),
        d.select([0, 1, 2, 3, 4, 5]).unwrap(),
        d.select([8, 7, 6, 5, 4, 3, 2, 1, 0]).unwrap(),
      ] {
      for mode in [VRS, NDRS] {
        let results = evaluate(targets, peers, mode, output=true, refine=true)
        let t = results[0].unwrap()
        assert_eq(t.factor, 2.0)
        for i, name in t.reference_names {
          assert_eq(
            t.weights[i],
            if name == "A" || name == "B" {
              0.5
            } else {
              0.0
            },
          )
        }
        let summary = summarize(results, output=true).unwrap()
        assert_eq(summary.rows[0].unit, "U")
        assert_eq(summary.rows[1].rank, 2)
        assert_eq(summary.rows[1].score, 0.5)
        assert_true(output_radial(short, 0, peers, mode) is Err(Infeasible))
        assert_eq(
          additive(targets, 0, peers, mode).unwrap().normalized_gain,
          1.0,
        )
        assert_eq(
          directional(targets, 0, peers, mode, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
          1.0,
        )
      }
    }
  }
}

///|
test "an anchored product preserves adjacent readings and exact tick ratios" {
  for (step, n) in [(0.1, 3.0), (0.01, 35.0), (1.0e-7, 13.0)] {
    let t = n * step
    let unit = tick_unit(t, step)
    assert_eq(
      tick_measurement(t, step, unit).compare(decimal_measurement(t)),
      0,
    )
    for k in [1.0, 2.0, n, 17.0, 384.0, 1000000.0] {
      let x = k * step
      let tick = tick_measurement(x, step, unit)
      assert_eq(tick.compare(precise(k).mul(unit)), 0)
      let mut previous = tick_measurement(
        (x.reinterpret_as_int64() - 4L).reinterpret_as_double(),
        step,
        unit,
      )
      for i in -3..<5 {
        let v = (x.reinterpret_as_int64() + i.to_int64()).reinterpret_as_double()
        let current = tick_measurement(v, step, unit)
        assert_true(previous.compare(current) < 0)
        previous = current
      }
    }
  }
}

///|
test "omitting a blocker cannot move a competing decimal spelling" {
  // The third input excludes both D and E. A and B would need weight
  // 1/2 each, but their mean second input is 2.00000000000000005.
  // Removing E exposes D, which must not relax B's first input.
  let d = Dataset::new(
    ["A", "B", "D", "E", "T"],
    [
      [0.1, 3.1, 1.0],
      [0.3, 0.9000000000000001, 1.0],
      [3.0 * 0.1, 0.5, 2.0],
      [0.3, 0.5, 2.0],
      [0.2, 2.0, 1.0],
    ],
    [[2.0], [2.0], [0.5], [0.5], [1.0]],
  ).unwrap()
  let s = sensitivity(d, 4, d, VRS, output=true).unwrap()
  assert_eq(s.baseline.factor, 1.0)
  assert_eq(s.exclusions[3].result.unwrap().factor, 1.0)
  assert_eq(s.maximum, 1.0)
  let external = d.select([0, 1, 2, 3]).unwrap()
  for r in [external, external.select([0, 1, 2]).unwrap()] {
    assert_true(output_radial(d, 4, r, VRS) is Err(Infeasible))
    assert_true(additive(d, 4, r, VRS) is Err(Infeasible))
    assert_true(
      directional(d, 4, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
    )
  }
}

///|
test "one matching peer cannot relocate a decimal face when the rest have zero weight" {
  // The first input at the midpoint is .35000000000000002. The third
  // coordinate excludes both other grid observations, even in the dual.
  let x = [
    [0.34, 3.0, 1.0],
    [0.36000000000000004, 1.0, 1.0],
    [0.01, 5.0, 2.0],
    [0.36, 0.5, 2.0],
  ]
  let t = [[0.35000000000000003, 2.0, 1.0]]
  let refs = Dataset::new(["A", "B", "C", "D"], x, [
    [2.0],
    [2.0],
    [0.25],
    [0.25],
  ]).unwrap()
  let row = Dataset::new(["T"], t, [[1.0]]).unwrap()
  let goal = Dataset::new(["T"], [[2.0]], t).unwrap()
  let dual = Dataset::new(["A", "B", "C", "D"], [[1.0], [1.0], [4.0], [4.0]], [
    x[0],
    x[1],
    [0.01, 5.0, 0.25],
    [0.36, 0.5, 0.25],
  ]).unwrap()
  for peers in [refs, refs.select([0, 1]).unwrap()] {
    for mode in [VRS, NDRS] {
      let r = radial_refined(row, 0, peers, mode, output=true).unwrap()
      assert_eq(r.factor, 2.0)
      // Refinement minimizes the second input up to the first bound.
      // lambda_B = (T - A) / (B - A), using exact decimal differences.
      assert_eq(r.weights[0], 1000000000000001.0 / 2000000000000004.0)
      assert_eq(r.weights[1], 1000000000000003.0 / 2000000000000004.0)
    }
  }
  for mode in [VRS, NIRS] {
    assert_true(input_radial(goal, 0, dual, mode) is Err(Infeasible))
    assert_true(additive(goal, 0, dual, mode) is Err(Infeasible))
    assert_true(
      directional(goal, 0, dual, mode, [1.0], [0.0, 0.0, 0.0])
      is Err(Infeasible),
    )
  }
}

///|
test "mixed faces retain nonbinding unit evidence when the anchor is dominated" {
  // The two bounds at an output of 2 force exactly 1/3 A and 2/3 B.
  // B is off the tenths grid. C supplies the unit but has zero weight,
  // both before and after D dominates it. No weight may move to T.
  let d = Dataset::new(
    ["A", "B", "C", "D", "T"],
    [[3.0 * 0.1, 3.0], [0.45, 1.5], [0.1, 6.0], [0.05, 6.0], [0.4, 2.0]],
    [[2.0], [2.0], [0.5], [0.5], [1.0]],
  ).unwrap()
  for
    r in [
      d,
      d.select([0, 1, 2, 4]).unwrap(),
      d.select([0, 1, 3]).unwrap(),
      d.select([0, 1]).unwrap(),
    ] {
    let result = radial_refined(d, 4, r, VRS, output=true).unwrap()
    assert_eq(result.factor, 2.0)
    assert_eq(result.weights[0], 1.0 / 3.0)
    assert_eq(result.weights[1], 2.0 / 3.0)
    assert_eq(additive(d, 4, r, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(d, 4, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let s = sensitivity(d, 4, d, VRS, output=true).unwrap()
  assert_eq(s.baseline.factor, 2.0)
  for i in [2, 3, 4] {
    assert_eq(s.exclusions[i].result.unwrap().factor, 2.0)
  }
}

///|
test "mixed conversion bases keep the same row alignment after selection" {
  let d = Dataset::new(
    ["A", "B", "C", "D"],
    [[3.0 * 0.1, 3.0], [0.45, 1.5], [0.1, 6.0], [0.05, 6.0]],
    [[2.0], [2.0], [0.5], [0.5]],
  ).unwrap()
  // Only x2 uses visible coordinates. An original witness has no LP
  // variable in the selected table, but still has its own x2 reading.
  let t = Dataset::new(["T"], [[0.4, 4.0]], [[1.0]]).unwrap()
  let factors = [1.0, 2.0]
  let first = d.select([1, 0]).unwrap().rescale(factors, [1.0]).unwrap()
  let last = d.rescale(factors, [1.0]).unwrap().select([1, 0]).unwrap()
  for r in [first, last, pool_periods([first], 0, 1).unwrap()] {
    let p = output_radial(t, 0, r, VRS).unwrap()
    assert_eq(p.factor, 2.0)
    assert_eq(p.reference_names, r.names())
    assert_eq(p.weights, [2.0 / 3.0, 1.0 / 3.0])
  }
}
