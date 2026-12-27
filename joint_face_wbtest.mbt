///|
test "joint constraints determine zero weights before inferring a mixed unit" {
  // x2 + x3 <= 4 forces Z out. Without a redundant sum column neither
  // individual coordinate is extremal. The first midpoint is 1e-17 below T.
  for redundant in [false, true] {
    fn dims(v : Double, a : Double, b : Double) -> Array[Double] {
      if redundant {
        [v, a, b, a + b]
      } else {
        [v, a, b]
      }
    }
    let t = dims(0.30000000000000004, 2.0, 2.0)
    let a = dims(0.5, 1.0, 3.0)
    let b = dims(0.10000000000000006, 3.0, 1.0)
    let z = dims(0.1, 4.0, 4.0)
    let d = Dataset::new(["A", "B", "Z", "T"], [a, b, z, t], [
      [2.0],
      [2.0],
      [0.25],
      [1.0],
    ]).unwrap()
    let r = Dataset::new(["Z", "B", "A"], [z, b, a], [[0.25], [2.0], [2.0]]).unwrap()
    for mode in [VRS, NDRS] {
      let sol = radial_refined(d, 3, r, mode, output=true).unwrap()
      assert_eq(sol.factor, 2.0)
      assert_eq(sol.weights, [0.0, 0.5, 0.5])
      assert_eq(sol.projected_outputs, [2.0])
      assert_eq(super_efficiency(d, 3, mode, output=true).unwrap().factor, 2.0)
      assert_eq(additive(d, 3, r, mode).unwrap().normalized_gain, 1.0)
      assert_eq(
        directional(d, 3, r, mode, Array::make(t.length(), 0.0), [1.0]).unwrap().distance,
        1.0,
      )
    }
    let summary = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap()
    assert_eq(summary.rows[3].unit, "T")
    assert_eq(summary.rows[3].rank, 4)
    assert_eq(summary.rows[3].score, 0.5)
    let q = Dataset::new(["A", "B", "Z", "T"], [[1.0], [1.0], [4.0], [2.0]], [
      a,
      b,
      dims(0.1, 1.0, 1.0),
      t,
    ]).unwrap()
    for mode in [VRS, NIRS] {
      let peers = q.select([0, 1, 2]).unwrap()
      assert_true(input_radial(q, 3, peers, mode) is Err(Infeasible))
      assert_true(additive(q, 3, peers, mode) is Err(Infeasible))
      assert_true(
        directional(q, 3, peers, mode, [1.0], Array::make(t.length(), 0.0))
        is Err(Infeasible),
      )
      assert_eq(input_radial(q, 3, q, mode).unwrap().factor, 1.0)
    }
  }
}

///|
test "different false witnesses per coordinate cannot certify a joint face" {
  // A and B alone have 2*x2+x3 == 8. Each other row has a strict
  // excess, although either coordinate on its own admits a tick pair.
  let d = Dataset::new(["T"], [[0.30000000000000004, 2.0, 4.0]], [[1.0]]).unwrap()
  let peers = Dataset::new(
    ["U", "B", "A", "V"],
    [
      [0.1, 4.0, 2.0],
      [0.10000000000000006, 3.0, 2.0],
      [0.5, 1.0, 6.0],
      [0.1, 1.0, 7.0],
    ],
    [[0.25], [2.0], [2.0], [0.25]],
  ).unwrap()
  for mode in [VRS, NDRS] {
    let sol = output_radial(d, 0, peers, mode).unwrap()
    assert_eq(sol.factor, 2.0)
    assert_eq(sol.weights, [0.0, 0.5, 0.5, 0.0])
    let p = scale_panel(d, 0, peers, 10000).unwrap()
    assert_true(p.presolve > 0)
    assert_true(
      output_radial(d, 0, peers, mode, budget=sol.iterations - 1)
      is Err(IterationLimit),
    )
    assert_eq(
      output_radial(d, 0, peers, mode, budget=sol.iterations).unwrap().iterations,
      sol.iterations,
    )
    let a = additive(d, 0, peers, mode).unwrap()
    assert_eq(a.normalized_gain, 1.0)
    assert_true(
      additive(d, 0, peers, mode, budget=a.target.iterations - 1)
      is Err(IterationLimit),
    )
    assert_true(
      directional(d, 0, peers, mode, [], [1.0], budget=0) is Err(Invalid(_)),
    )
    assert_true(
      directional(d, 0, peers, mode, [0.0, 0.0, 0.0], [1.0e-12], budget=0)
      is Err(Invalid(_)),
    )
    let gx = [0.0, 0.0, 0.0]
    let v = directional(d, 0, peers, mode, gx, [1.0]).unwrap()
    assert_eq(v.distance, 1.0)
    assert_true(
      directional(d, 0, peers, mode, gx, [1.0], budget=v.iterations - 1)
      is Err(IterationLimit),
    )
  }
}

///|
test "support includes alternate rays and arbitrarily small positive weights" {
  // The first two coordinates must balance. Peer 7 can receive only a
  // tiny positive share; peer 9 cannot appear even at that scale.
  let tiny = decimal_measurement(1.0e-15)
  let rows = [
    [precise(1.0), precise(-1.0), precise(0.0), tiny],
    [precise(-1.0), precise(1.0), precise(0.0), tiny],
    [tiny.neg(), tiny.neg(), precise(1.0), precise(0.0)],
  ]
  let (active, _) = support_union([2, 4, 7, 9], rows, 100).unwrap()
  assert_eq(active, [2, 4, 7])
  let (all, _) = support_union([2, 4, 7, 9], [rows[0], rows[2]], 100).unwrap()
  assert_eq(all, [2, 4, 7, 9])
}

///|
test "two partial measurement columns can jointly exclude every false anchor" {
  let ids = ["A", "B", "U", "V", "T"]
  // 10*x2 + x3 is tight at A, B and T. Neither mixed column
  // can be used as the sole basis for deciding its own support.
  for redundant in [false, true] {
    let x = [
      [0.5, 0.4, 6.0],
      [0.10000000000000006, 0.6, 4.0],
      [0.1, 0.1, 10.0],
      [0.1, 0.7000000000000001, 4.0],
      [0.30000000000000004, 0.5, 5.0],
    ]
    let y = x.map(fn(row) { row.copy() })
    y[2][2] = 8.0
    y[3][2] = 1.0
    if redundant {
      for rows in [x, y] {
        for row in rows {
          row.push(10.0 * row[1] + row[2])
        }
      }
    }
    let d = Dataset::new(ids, x, [[2.0], [2.0], [0.25], [0.25], [1.0]]).unwrap()
    let q = Dataset::new(ids, [[1.0], [1.0], [4.0], [4.0], [2.0]], y).unwrap()
    for mode in [VRS, NDRS] {
      let p = radial_refined(d, 4, d, mode, output=true).unwrap()
      assert_eq(p.factor, 2.0)
      assert_eq(p.weights, [0.5, 0.5, 0.0, 0.0, 0.0])
      assert_false(strongly_efficient(d, 4, p).unwrap())
      assert_eq(
        sensitivity(d, 4, d, mode, output=true).unwrap().baseline.factor,
        2.0,
      )
      assert_eq(
        rolling_windows([d], 1, mode, output=true).unwrap()[0].results[4].unwrap().factor,
        2.0,
      )
    }
    for mode in [VRS, NIRS] {
      assert_true(super_efficiency(q, 4, mode) is Err(Infeasible))
      assert_eq(input_radial(q, 4, q, mode).unwrap().factor, 1.0)
    }
  }
}

///|
test "the other axis of a tick pair must use its own measurement unit" {
  let u = 1.0e-6
  let names = ["A", "B", "T", "D"]
  // An inactive observation may miss the lattice on both axes.
  for (low, high) in [(u, 0.4), (0.9 * u, 0.41)] {
    let d = Dataset::new(names, [[1.0], [1.0], [2.0], [4.0]], [
      [0.1, 5.0 * u],
      [0.5, u],
      [3.0 * 0.1, 3.0 * u],
      [0.05, low],
    ]).unwrap()
    let q = Dataset::new(
      names,
      [[u, 3.0 * 0.1], [9.0 * u, 0.1], [5.0 * u, 0.2], [1.01e-5, high]],
      [[2.0], [2.0], [1.0], [0.25]],
    ).unwrap()
    for mode in [VRS, NIRS] {
      let p = radial_refined(d, 2, d, mode).unwrap()
      assert_eq(p.factor, 0.5)
      assert_eq(p.weights, [0.5, 0.5, 0.0, 0.0])
      assert_eq(super_efficiency(d, 2, mode).unwrap().factor, 0.5)
    }
    assert_eq(scale_efficiency(d, 2).unwrap().scale_efficiency, 1.0)
    for mode in [VRS, NDRS] {
      assert_eq(radial_refined(q, 2, q, mode, output=true).unwrap().factor, 2.0)
      assert_eq(super_efficiency(q, 2, mode, output=true).unwrap().factor, 2.0)
    }
  }
}

///|
test "a jointly excluded neighbor cannot veto the target tick" {
  let u = 1.0e-6
  let ids = ["A", "B", "U", "T"]
  // The last two coordinates force U's weight to zero: its sum is
  // 4.5 on the input side and 3.5 on the output side, versus 4.
  let d = Dataset::new(
    ids,
    [
      [u, 3.0, 1.0],
      [9.0 * u, 1.0, 3.0],
      [0.000005, 1.5, 3.0],
      [5.0 * u, 2.0, 2.0],
    ],
    [[2.0], [2.0], [0.25], [1.0]],
  ).unwrap()
  let q = Dataset::new(ids, [[1.0], [1.0], [4.0], [2.0]], [
    [0.1, 3.0, 1.0],
    [0.5, 1.0, 3.0],
    [0.3, 2.5, 1.0],
    [3.0 * 0.1, 2.0, 2.0],
  ]).unwrap()
  for mode in [VRS, NDRS] {
    let a = radial_refined(d, 3, d, mode, output=true).unwrap()
    assert_eq(a.factor, 2.0)
    assert_eq(a.weights, [0.5, 0.5, 0.0, 0.0])
    assert_eq(super_efficiency(d, 3, mode, output=true).unwrap().factor, 2.0)
  }
  for mode in [VRS, NIRS] {
    let b = radial_refined(q, 3, q, mode).unwrap()
    assert_eq(b.factor, 0.5)
    assert_eq(b.weights, [0.5, 0.5, 0.0, 0.0])
    assert_eq(super_efficiency(q, 3, mode).unwrap().factor, 0.5)
  }
}

///|
test "external expansion does not depend on the order of conflicting extrema" {
  let u = 1.0e-6
  let ids = ["A", "B", "D", "T"]
  for swap in [false, true] {
    fn pair(a : Double, b : Double) -> Array[Double] {
      if swap {
        [b, a]
      } else {
        [a, b]
      }
    }
    let d = Dataset::new(
      ids,
      [pair(1.0, 3.0), pair(3.0, 1.0), pair(1.0, 5.0), [1.0, 1.0]],
      [[0.1, 3.0], [0.5, 1.0], [0.05, 0.5], [3.0 * 0.1, 2.0]],
    ).unwrap()
    let q = Dataset::new(
      ids,
      [[u, 3.0], [9.0 * u, 1.0], [1.01e-5, 4.0], [5.0 * u, 2.0]],
      [pair(3.0, 1.0), pair(1.0, 3.0), pair(3.0, 0.5), [3.0, 3.0]],
    ).unwrap()
    for (panel, output, expected) in [(d, false, 2.0), (q, true, 2.0 / 3.0)] {
      let t = panel.select([3]).unwrap()
      let r = panel.select([0, 1, 2]).unwrap()
      let results = evaluate(t, r, VRS, output~, refine=true)
      let sol = results[0].unwrap()
      assert_eq(sol.factor, expected)
      assert_eq(sol.weights, [0.5, 0.5, 0.0])
      assert_eq(summarize(results, output~).unwrap().failures, 0)
      assert_eq(
        super_efficiency(panel, 3, VRS, output~).unwrap().factor,
        expected,
      )
    }
  }
}

///|
test "external tick support survives an infeasible unchanged target" {
  // Both output constraints force the half mixture. Neither input
  // alone is extreme, but no convex combination fits their sum of 3.
  let t = Dataset::new(["T"], [[1.5, 1.5]], [[3.0 * 0.1, 2.0]]).unwrap()
  let r = Dataset::new(["A", "B", "D"], [[1.0, 3.0], [3.0, 1.0], [3.0, 5.0]], [
    [0.1, 3.0],
    [0.5, 1.0],
    [0.05, 0.5],
  ]).unwrap()
  for mode in [VRS, NIRS] {
    let a = input_radial(t, 0, r, mode).unwrap()
    assert_eq(a.factor, 4.0 / 3.0)
    assert_eq(a.weights, [0.5, 0.5, 0.0])
    assert_eq(a.projected_inputs, [2.0, 2.0])
    assert_true(
      input_radial(t, 0, r, mode, budget=a.iterations - 1)
      is Err(IterationLimit),
    )
    assert_eq(
      input_radial(t, 0, r, mode, budget=a.iterations).unwrap().factor,
      a.factor,
    )
  }
}

///|
test "an excluded copy of the target is not a certificate of joint support" {
  let u = 1.0e-6
  let ids = ["A", "B", "D", "T"]
  let d = Dataset::new(ids, [[1.0], [3.0], [4.0], [1.5]], [
    [0.1, 3.0],
    [0.5, 1.0],
    [0.05, 0.5],
    [3.0 * 0.1, 2.0],
  ]).unwrap()
  let q = Dataset::new(
    ids,
    [[u, 3.0], [9.0 * u, 1.0], [1.01e-5, 4.0], [5.0 * u, 2.0]],
    [[1.0], [3.0], [0.25], [2.5]],
  ).unwrap()
  for mode in [VRS, NIRS] {
    let p = super_efficiency(d, 3, mode).unwrap()
    assert_eq(p.factor, 4.0 / 3.0)
    assert_eq(p.weights, [0.5, 0.5, 0.0])
  }
  for mode in [VRS, NDRS] {
    let p = super_efficiency(q, 3, mode, output=true).unwrap()
    assert_eq(p.factor, 0.8)
    assert_eq(p.weights, [0.5, 0.5, 0.0])
  }
}

///|
test "two partial grids can certify one measured projection simultaneously" {
  // D is not dominated: it trades a better objective for two worse
  // coordinates. A+B exactly saturate the sum of both measured bounds,
  // so D still has zero weight. The two target readings are products.
  for output in [false, true] {
    let (u, k, off) = if output {
      (1.0e-6, 9.0, 1.01e-5)
    } else {
      (0.1, 5.0, 0.05)
    }
    let v = (k + 1.0) / 2.0 * u
    let fixed = [[u, k * u], [k * u, u], [off, off], [v, v]]
    let (x, y, expected) = if output {
      (fixed, [[2.0], [2.0], [3.0], [1.0]], 2.0)
    } else {
      ([[1.0], [1.0], [0.5], [2.0]], fixed, 0.5)
    }
    let d = Dataset::new(["A", "B", "D", "T"], x, y).unwrap()
    let a = radial_refined(d, 3, d, VRS, output~).unwrap()
    assert_eq(a.factor, expected)
    assert_eq(a.weights, [0.5, 0.5, 0.0, 0.0])
    assert_eq(super_efficiency(d, 3, VRS, output~).unwrap().factor, expected)
    assert_eq(
      additive(d, 3, d, VRS).unwrap().normalized_gain,
      (1.0 - expected).abs(),
    )
    let s = summarize(evaluate(d, d, VRS, output~), output~).unwrap()
    assert_eq(s.failures, 0)
    assert_eq(s.rows[3].unit, "T")
    assert_eq(s.rows[3].rank, 4)
    assert_eq(s.rows[3].score, 0.5)
  }
}

///|
test "a scalar change to the radial side cannot change external feasibility" {
  // D spells the target's tick differently but misses the other bound.
  // The two independent readings A,B still certify the very same midpoint.
  let names = ["A", "B", "D"]
  let ids = ["one", "two"]
  let x = Dataset::new(names, [[1.0], [1.0], [4.0]], [
    [0.1, 3.0],
    [0.5, 1.0],
    [0.3, 1.5],
  ]).unwrap()
  let a = Dataset::new(ids, [[1.0], [2.0]], Array::make(2, [3.0 * 0.1, 2.0])).unwrap()
  let u = 1.0e-6
  let y = Dataset::new(names, [[u, 3.0], [9.0 * u, 1.0], [5.0e-6, 2.5]], [
    [2.0],
    [2.0],
    [0.25],
  ]).unwrap()
  let b = Dataset::new(ids, Array::make(2, [5.0 * u, 2.0]), [[2.0], [1.0]]).unwrap()
  for i, factor in [1.0, 2.0] {
    for mode in [VRS, NIRS] {
      let sol = radial_refined(a, i, x, mode).unwrap()
      assert_eq(sol.factor, 1.0 / factor)
      assert_eq(sol.weights, [0.5, 0.5, 0.0])
      assert_eq(input_radial(a, i, x, mode).unwrap().factor, sol.factor)
    }
    for mode in [VRS, NDRS] {
      let sol = radial_refined(b, i, y, mode, output=true).unwrap()
      assert_eq(sol.factor, factor)
      assert_eq(sol.weights, [0.5, 0.5, 0.0])
      assert_eq(output_radial(b, i, y, mode).unwrap().factor, sol.factor)
    }
  }
}

///|
test "one-ulp competitors at both ends of a bracket preserve radial scaling" {
  let u = 1.0e-6
  let names = ["A", "B", "D"]
  let target = Dataset::new(["a", "b"], Array::make(2, [5.0 * u, 2.0]), [
    [2.0],
    [1.0],
  ]).unwrap()
  let dual = Dataset::new(
    ["a", "b"],
    [[1.0], [2.0]],
    Array::make(2, [3.0 * 0.1, 2.0]),
  ).unwrap()
  for side in [1L, -1L] {
    fn near(v : Double) -> Double {
      (v.reinterpret_as_int64() + side).reinterpret_as_double()
    }
    for (m, n, v) in [(u, 0.1, 3.0), (9.0 * u, 0.5, 1.0)] {
      let x = Dataset::new(
        names,
        [
          [u, 3.0],
          [9.0 * u, 1.0],
          [near(m), (v.reinterpret_as_int64() - 1L).reinterpret_as_double()],
        ],
        [[2.0], [2.0], [0.25]],
      ).unwrap()
      let y = Dataset::new(names, [[1.0], [1.0], [4.0]], [
        [0.1, 3.0],
        [0.5, 1.0],
        [near(n), (v.reinterpret_as_int64() + 1L).reinterpret_as_double()],
      ]).unwrap()
      for i, f in [1.0, 2.0] {
        let a = radial_refined(target, i, x, VRS, output=true).unwrap()
        let b = radial_refined(dual, i, y, VRS).unwrap()
        assert_eq(a.factor, f)
        assert_eq(b.factor, 1.0 / f)
        assert_eq(a.weights, [0.5, 0.5, 0.0])
        assert_eq(b.weights, a.weights)
      }
    }
  }
}

///|
test "an extra mixed anchor cannot erase an attainable best cost" {
  let v = 3.0 * 0.1
  let t = Dataset::new(["one", "two"], [[1.0], [2.0]], [[0.2, v], [0.2, v]]).unwrap()
  // In literal decimal coordinates 0.40000000000000008 A and the
  // remaining share of B meet both bounds. No row costs less than 1.
  for c in [0.04, 0.5, 0.5500000000000002, 0.6] {
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [4.0]], [
      [0.05, 0.675],
      [v, 0.05],
      [0.1, c],
    ]).unwrap()
    for mode in [VRS, NIRS] {
      for i, f in [1.0, 0.5] {
        let sol = radial_refined(t, i, r, mode).unwrap()
        assert_eq(sol.factor, f)
        assert_eq(sol.weights[2], 0.0)
        assert_eq(input_radial(t, i, r, mode).unwrap().factor, f)
      }
    }
  }
}

///|
test "a neighboring endpoint cannot invert the order of nested bounds" {
  let v = 3.0 * 0.1
  let d = Dataset::new(
    ["A", "B", "C", "strong", "weak"],
    [[1.0], [1.0], [0.5], [2.0], [2.0]],
    [
      [0.1, 4.0, 2.0],
      [7.0 * 0.1, 1.0, 2.0],
      [0.7, 0.5, 1.0],
      [v, 3.0, 2.0],
      [v, 3.0, 1.0],
    ],
  ).unwrap()
  let refs = d.select([0, 1, 2]).unwrap()
  for mode in [VRS, NIRS] {
    for i in [3, 4] {
      let sol = radial_refined(d, i, refs, mode).unwrap()
      assert_eq(sol.factor, 0.5)
      assert_eq(sol.weights, [2.0 / 3.0, 1.0 / 3.0, 0.0])
      assert_eq(radial_refined(d, i, d, mode).unwrap().factor, 0.5)
      assert_eq(super_efficiency(d, i, mode).unwrap().factor, 0.5)
    }
  }
}

///|
test "a mixed column preserves an attainable combination with unequal costs" {
  let v = 3.0 * 0.1
  let refs = Dataset::new(["A", "B", "C"], [[1.0], [2.0], [4.0]], [
    [0.05, 0.675],
    [v, 0.05],
    [0.1, 0.5500000000000002],
  ]).unwrap()
  for cost in [0.5, 1.6, 2.0, 4.0] {
    let data = Dataset::new(["T"], [[cost]], [[0.2, v]]).unwrap()
    let sol = radial_refined(data, 0, refs, VRS).unwrap()
    assert_true((sol.factor * cost - 1.6).abs() < 1.0e-14)
    assert_eq(sol.weights[2], 0.0)
    assert_true(
      input_radial(data, 0, refs, VRS, budget=sol.iterations) is Ok(_),
    )
  }
}

///|
test "relaxing a third input preserves a product projection with nonuniform shares" {
  // In ticks the first two budgets sum to 12. A and B each use 12,
  // but D needs 21. Relaxing the third budget cannot admit any D or
  // destroy the original 3:2 mix, even though D produces more.
  let u = 1.0e-6
  let r = Dataset::new(
    ["A", "B", "D"],
    [[u, 11.0, 2.0], [11.0 * u, 1.0, 2.0], [1.0e-5, 11.0, 3.0]],
    [[2.0], [2.0], [3.0]],
  ).unwrap()
  let t = Dataset::new(
    ["strict", "loose"],
    [[5.0 * u, 7.0, 2.0], [5.0 * u, 7.0, 3.0]],
    [[1.0], [1.0]],
  ).unwrap()
  for i in 0..<2 {
    let sol = radial_refined(t, i, r, VRS, output=true).unwrap()
    assert_eq(sol.factor, 2.0)
    assert_true((sol.weights[0] - 0.6).abs() < 1.0e-14)
    assert_true((sol.weights[1] - 0.4).abs() < 1.0e-14)
    assert_eq(sol.weights[2], 0.0)
    assert_eq(output_radial(t, i, r, VRS).unwrap().factor, 2.0)
  }
}

///|
test "the same contraction must satisfy both input budgets" {
  // C lowers only one cost. When the inputs of A and B differ, the
  // optimum balances the two budgets. The output constraints give
  // b = 1/3 + 2c/15. Solving 1+b+c = 2-b-1.1c gives c = 10/71.
  let sizes = [1.0, 1.25, 1.5, 1.8, 2.0]
  let t = Dataset::new(
    ["a", "b", "c", "d", "e"],
    sizes.map(fn(k) { [k, k] }),
    Array::make(5, [3.0 * 0.1, 5.0]),
  ).unwrap()
  for
    (a, b, best, weights) in [
      ([1.0, 1.0], [1.0, 1.0], 1.0, [2.0 / 3.0, 1.0 / 3.0, 0.0]),
      (
        [1.0, 2.0],
        [2.0, 1.0],
        106.0 / 71.0,
        [36.0 / 71.0, 25.0 / 71.0, 10.0 / 71.0],
      ),
    ] {
    let r = Dataset::new(["A", "B", "C"], [a, b, [2.0, 0.9]], [
      [0.1, 7.0],
      [7.0 * 0.1, 1.0],
      [0.02, 7.8],
    ]).unwrap()
    for mode in [VRS, NIRS] {
      let results = evaluate(t, r, mode, refine=true)
      let report = summarize(results).unwrap()
      for i, k in sizes {
        let sol = results[i].unwrap()
        assert_true((k * sol.factor - best).abs() < 1.0e-14)
        assert_eq(sol.weights, weights)
        assert_eq(report.rows[i].rank, i + 1)
        assert_eq(report.rows[i].unit, ["a", "b", "c", "d", "e"][i])
      }
    }
  }
}

///|
test "a fixed reference frontier includes the midpoint of feasible projections" {
  // The two radial endpoints use C with shares 0 and 1/2. Their
  // midpoint must be attainable with share 1/4, in either orientation.
  let names = ["A", "B", "C"]
  let rows = ["left", "midpoint", "right"]
  let ri = Dataset::new(names, [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5]], [
    [0.1, 7.0],
    [7.0 * 0.1, 1.0],
    [0.02, 7.8],
  ]).unwrap()
  let ti = Dataset::new(
    rows,
    [[1.0, 2.0], [1.25, 1.625], [1.5, 1.25]],
    Array::make(3, [3.0 * 0.1, 5.0]),
  ).unwrap()
  let ro = Dataset::new(
    names,
    [[1.0e-6, 45.0], [45.0 * 1.0e-6, 1.0], [1.0e-8, 45.99]],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0]],
  ).unwrap()
  let to = Dataset::new(rows, Array::make(3, [5.0 * 1.0e-6, 41.0]), [
    [2.0, 1.0],
    [1.625, 1.5],
    [1.25, 2.0],
  ]).unwrap()
  for (t, r, out) in [(ti, ri, false), (to, ro, true)] {
    let batch = evaluate(t, r, VRS, output=out, refine=true)
    for i, expected in [0.0, 0.25, 0.5] {
      let sol = batch[i].unwrap()
      assert_eq(sol.factor, 1.0)
      assert_true((sol.weights[2] - expected).abs() < 1.0e-14)
      assert_eq(additive(t, i, r, VRS).unwrap().normalized_gain, 0.0)
      let d = directional(t, i, r, VRS, [1.0, 1.0], [0.0, 0.0]).unwrap()
      assert_eq(d.distance, 0.0)
    }
  }
}

///|
test "a finer reference-only unit does not displace a jointly witnessed product" {
  // 3 * 0.1 is not 30 * 0.01. A and B alone can interpolate the
  // measured target; C must not make that projection infeasible.
  let t = Dataset::new(
    ["low", "high"],
    [[1.0], [2.0]],
    Array::make(2, [3.0 * 0.1, 5.0]),
  ).unwrap()
  for off in [0.01, 0.02, 0.025] {
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [2.0]], [
      [0.1, 7.0],
      [7.0 * 0.1, 1.0],
      [off, 8.0 - 10.0 * off],
    ]).unwrap()
    for i, weight in [1.0, 0.5] {
      let sol = radial_refined(t, i, r, VRS).unwrap()
      assert_eq(sol.factor, weight)
      assert_eq(sol.weights, [2.0 / 3.0, 1.0 / 3.0, 0.0])
    }
  }
}

///|
test "a tradeoff on another ray cannot displace a feasible projection after relaxation" {
  let names = ["A", "B", "C"]
  let rows = ["strict", "loose"]
  let ri = Dataset::new(names, [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5]], [
    [0.1, 7.0, 2.0],
    [7.0 * 0.1, 1.0, 2.0],
    [0.012499999999999999, 7.875, 1.0],
  ]).unwrap()
  let ti = Dataset::new(rows, Array::make(2, [1.0, 2.0]), [
    [3.0 * 0.1, 5.0, 2.0],
    [3.0 * 0.1, 5.0, 1.0],
  ]).unwrap()
  let ro = Dataset::new(
    names,
    [
      [1.0e-6, 45.0, 1.0],
      [45.0 * 1.0e-6, 1.0, 1.0],
      [1.0000000000000002e-8, 45.99, 2.0],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0]],
  ).unwrap()
  let to = Dataset::new(
    rows,
    [[5.0 * 1.0e-6, 41.0, 1.0], [5.0 * 1.0e-6, 41.0, 2.0]],
    Array::make(2, [2.0, 1.0]),
  ).unwrap()
  for (t, r, out) in [(ti, ri, false), (to, ro, true)] {
    let batch = evaluate(t, r, VRS, output=out, refine=true)
    let report = summarize(batch, output=out).unwrap()
    for i in 0..<2 {
      let sol = batch[i].unwrap()
      assert_eq(sol.factor, 1.0)
      assert_eq(sol.weights[2], 0.0)
      assert_eq(report.rows[i].rank, 1)
      let gain = if i == 0 { 0.0 } else if out { 0.5 } else { 1.0 }
      assert_eq(additive(t, i, r, VRS).unwrap().normalized_gain, gain)
      assert_true(
        radial_refined(t, i, r, VRS, output=out, budget=sol.iterations) is Ok(_),
      )
    }
  }
}

///|
test "a tradeoff peer cannot revoke a projection on a different ray" {
  let names = ["A", "B", "C", "D"]
  let rows = ["strict", "loose"]
  let ri = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 1.0]],
    [
      [0.1, 7.0, 2.0],
      [7.0 * 0.1, 1.0, 2.0],
      [0.012499999999999999, 7.875, 1.0],
      [0.1, 7.0, 2.0],
    ],
  ).unwrap()
  let ti = Dataset::new(rows, Array::make(2, [1.0, 2.0]), [
    [3.0 * 0.1, 5.0, 2.0],
    [3.0 * 0.1, 5.0, 1.0],
  ]).unwrap()
  let ro = Dataset::new(
    names,
    [
      [1.0e-6, 45.0, 1.0],
      [45.0 * 1.0e-6, 1.0, 1.0],
      [1.0000000000000002e-8, 45.99, 2.0],
      [1.0e-6, 45.0, 1.0],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [1.0, 2.0]],
  ).unwrap()
  let to = Dataset::new(
    rows,
    [[5.0 * 1.0e-6, 41.0, 1.0], [5.0 * 1.0e-6, 41.0, 2.0]],
    Array::make(2, [2.0, 1.0]),
  ).unwrap()
  for (t, r, out) in [(ti, ri, false), (to, ro, true)] {
    for mode in [VRS, if out { NDRS } else { NIRS }] {
      let batch = evaluate(t, r, mode, output=out, refine=true)
      let report = summarize(batch, output=out).unwrap()
      for i in 0..<2 {
        let sol = batch[i].unwrap()
        assert_eq(sol.factor, 1.0)
        assert_eq(sol.weights[2], 0.0)
        assert_eq(sol.weights[3], 0.0)
        assert_eq(report.rows[i].rank, 1)
      }
    }
  }
}

///|
test "excluded observations are unit witnesses, not projection variables" {
  let d = Dataset::new(
    ["A", "B", "C", "T"],
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.0, 2.0]],
    [
      [0.1, 7.0, 2.0],
      [7.0 * 0.1, 1.0, 2.0],
      [0.012499999999999999, 7.875, 1.0],
      [3.0 * 0.1, 5.0, 1.0],
    ],
  ).unwrap()
  let leave = super_efficiency(d, 3, VRS).unwrap()
  assert_eq(leave.factor, 1.0)
  assert_eq(leave.weights, [2.0 / 3.0, 1.0 / 3.0, 0.0])
  let r = d.select([3, 2, 0, 1]).unwrap().select([1, 2, 3]).unwrap()
  assert_eq(input_radial(d, 3, r, VRS).unwrap().weights, [
    0.0,
    2.0 / 3.0,
    1.0 / 3.0,
  ])
}

///|
test "incomparable decimal faces preserve nesting and convexity on both sides" {
  let v = 3.0 * 0.1
  let u = 1.0e-6
  let names = ["A", "B", "C", "strict", "loose"]
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 1.0],
      [7.0 * 0.1, 1.0, 1.0],
      [0.012499999999999999, 7.875, 2.0],
      [v, 5.0, 1.5],
      [v, 5.0, 1.0],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 2.0],
      [45.0 * u, 1.0, 2.0],
      [1.0000000000000002e-8, 45.99, 1.0],
      [5.0 * u, 41.0, 1.75],
      [5.0 * u, 41.0, 2.0],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  for
    (d, out, expected) in [
      (di, false, 248.0 / 275.0),
      (dout, true, 167.0 / 121.0),
    ] {
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let batch = evaluate(d, r, VRS, output=out)
      for i in [3, 4] {
        let sol = batch[i].unwrap()
        assert_eq(sol.factor, expected)
        assert_true(
          radial_refined(d, i, r, VRS, output=out, budget=sol.iterations - 1)
          is Err(IterationLimit),
        )
      }
    }
    let r = d.select([0, 1, 2]).unwrap()
    // Take two projections on distinct rays. Their midpoint must still
    // be attainable with the fixed observations left unchanged.
    let ends = [[1.0, 2.0], [2.0, 0.5]]
    let points = if out { [[2.0, 1.0], [0.5, 3.0]] } else { ends }
    let fixed = if out { d.xs[4] } else { d.ys[4] }
    fn panel(a : Array[Array[Double]]) -> Dataset {
      let other = Array::make(a.length(), fixed)
      if out {
        Dataset::new(["L", "R"], other, a).unwrap()
      } else {
        Dataset::new(["L", "R"], a, other).unwrap()
      }
    }
    let z = evaluate(panel(points), r, VRS, output=out).map(fn(row) {
      let sol = row.unwrap()
      if out {
        sol.projected_outputs
      } else {
        sol.projected_inputs
      }
    })
    let mid = z[0].mapi(fn(i, a) { (a + z[1][i]) / 2.0 })
    let f = radial_refined(panel([mid, mid]), 0, r, VRS, output=out).unwrap().factor
    assert_true(if out { f >= 1.0 - 1.0e-12 } else { f <= 1.0 + 1.0e-12 })
  }
}

///|
test "redundant demands cannot switch a supporting line between two targets" {
  let v = 3.0 * 0.1
  let u = 1.0e-6
  let names = ["A", "B", "C", "strict", "loose"]
  // Every mixture has y3 >= 3 and y4 >= 2. Neither lower bound
  // distinguishes the last two units. Their exact decimal optimum
  // has b:c = 23:32 to public precision, hence theta = 248/275.
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 6.0, 2.0],
      [7.0 * 0.1, 1.0, 6.0, 2.0],
      [0.012499999999999999, 7.875, 3.0, 4.0],
      [v, 5.0, 1.50001, 1.0],
      [v, 5.0, 1.49999, 1.0],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 2.0, 1.0],
      [45.0 * u, 1.0, 2.0, 1.0],
      [1.0000000000000002e-8, 45.99, 1.0, 3.0],
      [5.0 * u, 41.0, 1.75, 3.0],
      [5.0 * u, 41.0, 2.0, 3.0],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  for
    (d, out, expected) in [
      (di, false, 248.0 / 275.0),
      (dout, true, 167.0 / 121.0),
    ] {
    for r in [d, d.select([2, 1, 0]).unwrap()] {
      for refine in [false, true] {
        let results = evaluate(d, r, VRS, output=out, refine~)
        let rows = summarize(results, output=out).unwrap().rows
        assert_eq(rows[3].rank, rows[4].rank)
        for i in [3, 4] {
          let s = results[i].unwrap()
          near(s.factor, expected)
          assert_eq(s.weights, results[3].unwrap().weights)
          let gx = Array::make(d.xs[i].length(), if out { 0.0 } else { 1.0 })
          let gy = Array::make(d.ys[i].length(), if out { 1.0 } else { 0.0 })
          near(
            directional(d, i, r, VRS, gx, gy).unwrap().distance,
            (expected - 1.0).abs(),
          )
          assert_true(additive(d, i, r, VRS).unwrap().normalized_gain > 0.0)
        }
      }
    }
  }
}

///|
test "independent mixed units preserve radial order and deletion bounds" {
  let v = 3.0 * 0.1
  let u = 1.0e-6
  let names = ["A", "B", "C", "strict", "loose"]
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 1.0, 5.0, 0.1],
      [7.0 * 0.1, 1.0, 1.0, 5.0, 7.0 * 0.1],
      [0.012499999999999999, 7.875, 2.0, 1.0, 0.35],
      [v, 5.0, 1.5, 1.0, 0.2],
      [v, 5.0, 1.0, 1.0, 0.2],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 2.0, 1.0, 0.1],
      [45.0 * u, 1.0, 2.0, 1.0, v],
      [1.0000000000000002e-8, 45.99, 1.0, 5.0, 0.15],
      [5.0 * u, 41.0, 1.75, 5.0, 0.2],
      [5.0 * u, 41.0, 2.0, 5.0, 0.2],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  for
    (d, out, expected) in [
      (di, false, 248.0 / 275.0),
      (dout, true, 167.0 / 121.0),
    ] {
    // The first two fixed axes determine an exposed edge. The fifth
    // has different nonintegral readings; it cannot mask that edge.
    for r in [d, d.select([0, 1, 2]).unwrap()] {
      let results = evaluate(d, r, VRS, output=out, refine=true)
      let rows = summarize(results, output=out).unwrap().rows
      assert_eq(rows[3].rank, rows[4].rank)
      for i in [3, 4] {
        near(results[i].unwrap().factor, expected)
        let gx = Array::make(d.xs[i].length(), if out { 0.0 } else { 1.0 })
        let gy = Array::make(d.ys[i].length(), if out { 1.0 } else { 0.0 })
        near(
          directional(d, i, r, VRS, gx, gy).unwrap().distance,
          (expected - 1.0).abs(),
        )
        assert_true(additive(d, i, r, VRS).unwrap().normalized_gain > 0.0)
      }
    }
    let s = sensitivity(d, 4, d, VRS, output=out).unwrap()
    near(s.baseline.factor, expected)
    // Padding a reduced solution with zero gives a full-set solution.
    for exclusion in s.exclusions {
      let f = exclusion.result.unwrap().factor
      assert_true(
        if out {
          f <= expected + 1.0e-12
        } else {
          f >= expected - 1.0e-12
        },
      )
      if !out && exclusion.excluded == "A" {
        near(f, expected)
      }
    }
  }
}

///|
test "joint supporting planes survive split constraints and zero-weight peers" {
  let v = 3.0 * 0.1
  let c = 0.012499999999999999
  let u = 1.0e-6
  let e = 1.0000000000000002e-8
  let names = ["A", "B", "C", "D", "strict", "loose"]
  // The mean of the second and last bounds exposes the limiting face.
  // C and D miss opposite bounds individually; neither may be discarded.
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [2.0, 0.5], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 1.0, 5.0, 7.0],
      [7.0 * 0.1, 1.0, 1.0, 5.0, 1.0],
      [c, 8.875, 2.0, 1.0, 6.875],
      [c, 6.875, 2.0, 1.0, 8.875],
      [v, 5.0, 1.5, 1.0, 5.0],
      [v, 5.0, 1.0, 1.0, 5.0],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 2.0, 1.0, 45.0],
      [45.0 * u, 1.0, 2.0, 1.0, 1.0],
      [e, 46.99, 1.0, 5.0, 44.99],
      [e, 44.99, 1.0, 5.0, 46.99],
      [5.0 * u, 41.0, 1.75, 5.0, 41.0],
      [5.0 * u, 41.0, 2.0, 5.0, 41.0],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [0.5, 3.0], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  // Here D looks cheaper than every other row, but the final output
  // must reach 2 and no other row exceeds 2. Its weight must be zero.
  let gated = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [0.5, 0.5], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 1.0, 5.0, 2.0],
      [7.0 * 0.1, 1.0, 1.0, 5.0, 2.0],
      [c, 7.875, 2.0, 1.0, 2.0],
      [0.1, 8.0, 1.0, 5.0, 1.0],
      [v, 5.0, 1.5, 1.0, 2.0],
      [v, 5.0, 1.0, 1.0, 2.0],
    ],
  ).unwrap()
  for
    (d, out, expected, split) in [
      (di, false, 248.0 / 275.0, true),
      (dout, true, 167.0 / 121.0, true),
      (gated, false, 248.0 / 275.0, false),
    ] {
    for r in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let results = evaluate(d, r, VRS, output=out, refine=true)
      let rows = summarize(results, output=out).unwrap().rows
      assert_eq(rows[4].rank, rows[5].rank)
      for i in [4, 5] {
        let z = results[i].unwrap()
        near(z.factor, expected)
        if split {
          near(z.weights[2], z.weights[3])
          assert_true(z.weights[2] > 0.0)
        } else {
          assert_eq(z.weights[3], 0.0)
        }
      }
    }
    let s = sensitivity(d, 5, d, VRS, output=out).unwrap()
    near(s.baseline.factor, expected)
    if !out {
      near(s.minimum, expected)
    } else {
      near(s.maximum, expected)
    }
  }
}

///|
test "a bounded off-grid peer must not make a slack limit change the unit" {
  let names = ["A", "B", "C", "D", "strict", "loose"]
  let u = 1.0e-6
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.75, 0.75], [2.0, 1.25], [2.0, 1.25]],
    [
      [0.1, 7.0, 10.0, 5.0],
      [7.0 * 0.1, 1.0, 10.0, 5.0],
      [0.012499999999999999, 7.875, 11.0, 4.0],
      [0.030000000000000002, 7.7, 11.0, 1.0],
      [3.0 * 0.1, 5.0, 10.5, 4.25],
      [3.0 * 0.1, 5.0, 10.0, 4.25],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 2.0, 1.0, 2.0],
      [45.0 * u, 1.0, 2.0, 1.0, 2.0],
      [1.0000000000000002e-8, 45.99, 1.0, 5.0, 2.0],
      [9.999999999999999e-9, 45.99, 1.0, 5.0, 3.0],
      [5.0 * u, 41.0, 1.75, 5.0, 2.05],
      [5.0 * u, 41.0, 2.0, 5.0, 2.05],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [0.75, 2.75], [1.0, 1.0], [1.0, 1.0]],
  ).unwrap()
  // For the output case the last bound gives D <= 1/20. The common
  // optimum uses that full amount and C = 6999/19360. Neither case
  // requires mixing the two interpretations of the first coordinate.
  for
    (d, out, expected) in [
      (di, false, 248.0 / 275.0),
      (dout, true, 54023.0 / 38720.0),
    ] {
    for r in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let results = evaluate(d, r, VRS, output=out, refine=true)
      let rows = summarize(results, output=out).unwrap().rows
      assert_eq(rows[4].rank, rows[5].rank)
      for i in [4, 5] {
        let z = results[i].unwrap()
        near(z.factor, expected)
        near(z.weights[3], if out { 0.05 } else { 0.0 })
        near(z.weights[2], if out { 6999.0 / 19360.0 } else { 32.0 / 55.0 })
        assert_true(additive(d, i, r, VRS).unwrap().normalized_gain > 0.0)
      }
    }
    let s = sensitivity(d, 5, d, VRS, output=out).unwrap()
    near(s.baseline.factor, expected)
    if out {
      near(s.maximum, expected)
    } else {
      near(s.minimum, expected)
    }
  }
}

///|
test "relaxing an auxiliary cut keeps the zero weight endpoint available" {
  let names = ["A", "B", "C", "D", "strict", "loose"]
  let u = 1.0e-6
  let di = Dataset::new(
    names,
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.75, 0.75], [2.0, 2.5], [2.0, 2.5]],
    [
      [0.1, 7.0, 10.0],
      [7.0 * 0.1, 1.0, 10.0],
      [0.012499999999999999, 7.875, 9.0],
      [0.030000000000000002, 7.7, 9.0],
      [3.0 * 0.1, 5.0, 10.0],
      [3.0 * 0.1, 5.0, 9.75],
    ],
  ).unwrap()
  let dout = Dataset::new(
    names,
    [
      [u, 45.0, 10.0],
      [45.0 * u, 1.0, 10.0],
      [1.0000000000000002e-8, 45.99, 11.0],
      [9.999999999999999e-9, 45.99, 11.0],
      [5.0 * u, 41.0, 10.0],
      [5.0 * u, 41.0, 10.25],
    ],
    [[2.0, 1.0], [2.0, 1.0], [0.5, 3.0], [0.75, 2.75], [1.0, 0.8], [1.0, 0.8]],
  ).unwrap()
  // At the strict endpoint C + D = 0. At the relaxed input optimum,
  // C <= 2D and C+D <= 1/4 bind. For output, the two output ratios
  // coincide at D = 12/55, with C = 0.
  for
    (d, out, scores) in [
      (di, false, [0.8, 79.0 / 120.0]),
      (dout, true, [1.25, 19.0 / 11.0]),
    ] {
    for r in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let results = evaluate(d, r, VRS, output=out, refine=true)
      let rows = summarize(results, output=out).unwrap().rows
      assert_true(rows[5].rank > rows[4].rank)
      for k, want in scores {
        let i = k + 4
        let z = results[i].unwrap()
        near(z.factor, want)
        near(z.weights[2], if k == 0 || out { 0.0 } else { 1.0 / 6.0 })
        near(
          z.weights[3],
          if k == 0 {
            0.0
          } else if out {
            12.0 / 55.0
          } else {
            1.0 / 12.0
          },
        )
        near(super_efficiency(d, i, VRS, output=out).unwrap().factor, want)
        let gx = if out { [0.0, 0.0, 0.0] } else { [1.0, 1.0] }
        let gy = if out { [1.0, 1.0] } else { [0.0, 0.0, 0.0] }
        near(
          directional(d, i, r, VRS, gx, gy).unwrap().distance,
          (1.0 - want).abs(),
        )
        assert_true(additive(d, i, r, VRS).unwrap().normalized_gain > 0.0)
      }
    }
  }
}

///|
test "a duplicate peer column with a weaker demand cannot change the calibration" {
  let u = 3.0 * 0.1
  for swap in [true, false] {
    let r = Dataset::new(
      ["A", "B", "C", "D"],
      [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.75, 0.75]],
      [
        [0.1, 7.0, 0.1],
        [7.0 * 0.1, 1.0, 7.0 * 0.1],
        [0.012499999999999999, 7.875, 0.012499999999999999],
        [0.030000000000000002, 7.7, 0.030000000000000002],
      ],
    ).unwrap()
    let limits = [u, 0.99 * u, 0.5 * u, 0.001]
    let d = Dataset::new(
      ["equal", "near", "half", "slack"],
      limits.map(fn(_) { [2.0, 1.25] }),
      limits.map(fn(v) { if swap { [v, 5.0, u] } else { [u, 5.0, v] } }),
    ).unwrap()
    // The second output binds with B:C=23:32, giving input 62/55.
    for refine in [false, true] {
      let results = evaluate(d, r, VRS, refine~)
      let rows = summarize(results).unwrap().rows
      for i, limit in limits {
        let z = results[i].unwrap()
        near(z.factor, 248.0 / 275.0)
        near(z.weights[2], 32.0 / 55.0)
        near(z.output_slacks[if swap { 0 } else { 2 }], u - limit)
        assert_eq(rows[i].rank, 1)
        near(
          directional(d, i, r, VRS, [1.0, 1.0], [0.0, 0.0, 0.0]).unwrap().distance,
          27.0 / 275.0,
        )
      }
    }
  }
}

///|
test "separate best auxiliary levels do not certify their joint feasibility" {
  let r = Dataset::new(
    ["A", "B", "C", "D"],
    [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.75, 0.75]],
    [
      [0.1, 7.0, 10.0, 5.0],
      [7.0 * 0.1, 1.0, 10.0, 5.0],
      [0.012499999999999999, 7.875, 11.0, 4.0],
      [0.0125, 7.875, 11.0, 1.0],
    ],
  ).unwrap()
  let d = Dataset::new(["strict", "loose"], [[2.0, 1.25], [2.0, 1.25]], [
    [3.0 * 0.1, 5.0, 10.5, 4.375],
    [3.0 * 0.1, 5.0, 10.0, 4.375],
  ]).unwrap()
  // y1 limits C+D to 32/55. C saves more of x2 than D and attains
  // the bound together with B, meeting both extra requirements.
  for refine in [false, true] {
    let results = evaluate(d, r, VRS, refine~)
    let rows = summarize(results).unwrap().rows
    for i in 0..<2 {
      let z = results[i].unwrap()
      near(z.factor, 248.0 / 275.0)
      near(z.weights[2], 32.0 / 55.0)
      near(z.weights[3], 0.0)
      assert_eq(rows[i].rank, 1)
    }
  }
}

///|
test "an inactive third restriction and exact copies preserve the external projection" {
  let u = 3.0 * 0.1
  let first = [0.1, 7.0 * 0.1, 0.012499999999999999, 0.030000000000000002]
  let second = [7.0, 1.0, 7.875, 7.7]
  // The B:C mixture 23:32 attains the bound 62/55 on input 2.
  // A redundant third restriction must not change the same optimum,
  // whether or not its value is constant on the two tick witnesses.
  for
    (extra, limit) in [
      ([9.0, 7.0, 3.0, 4.0], 0.1),
      ([9.0, 9.0, 3.0, 4.0], 0.1),
      (first.map(fn(y) { 2.0 * y }), 2.0 * u),
      (first.map(fn(y) { 0.5 * y }), 0.5 * u),
    ] {
    let r = Dataset::new(
      ["A", "B", "C", "D"],
      [[1.0, 2.0], [1.0, 2.0], [2.0, 0.5], [1.75, 0.75]],
      first.mapi(fn(i, y) { [y, second[i], extra[i]] }),
    ).unwrap()
    let d = Dataset::new(["target"], [[2.0, 1.25]], [[u, 5.0, limit]]).unwrap()
    for mode in [VRS, NIRS] {
      for refine in [false, true] {
        let z = evaluate(d, r, mode, refine~)[0].unwrap()
        near(z.factor, 248.0 / 275.0)
        near(z.weights[1], 23.0 / 55.0)
        near(z.weights[2], 32.0 / 55.0)
      }
      near(
        directional(d, 0, r, mode, [1.0, 1.0], [0.0, 0.0, 0.0]).unwrap().distance,
        27.0 / 275.0,
      )
    }
  }
}

///|
test "a fractional frontier peer cannot invalidate a mixture when a budget increases" {
  let budgets = [0.35, 0.35000000000000003, 0.3500000000000001]
  let peers = [[0.2, 3.0], [6.0 * 0.1, 1.0], [0.35, 4.0]]
  let units = budgets.map(fn(v) { [v, 2.25] })
  let reference = Dataset::new(["A", "B", "C"], peers, [[2.0], [2.0], [3.0]]).unwrap()
  let ext = Dataset::new(["T", "U", "V"], units, [[1.0], [1.0], [1.0]]).unwrap()
  let both = Dataset::new(["A", "B", "C", "T", "U", "V"], [..peers, ..units], [
    [2.0],
    [2.0],
    [3.0],
    [1.0],
    [1.0],
    [1.0],
  ]).unwrap()
  // A:B=5:3 consumes exactly (0.35, 2.25). Relaxing x1 must not
  // remove this feasible solution or demote the stricter target.
  for (d, r, start) in [(ext, reference, 0), (both, both, 3)] {
    for refine in [false, true] {
      let results = evaluate(d, r, VRS, output=true, refine~)
      let rows = summarize(results, output=true).unwrap().rows
      for i in start..<(start + 3) {
        let z = results[i].unwrap()
        near(z.factor, 2.0)
        near(z.weights[1], 3.0 / 8.0)
        assert_eq(rows[i].rank, rows[start].rank)
      }
    }
    for i in start..<(start + 2) {
      near(directional(d, i, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 1.0)
      near(additive(d, i, r, VRS).unwrap().normalized_gain, 1.0)
    }
  }
}

///|
test "a product at ten micro units remains feasible with a fractional outsider" {
  let tick = 1.0e-6
  let d = Dataset::new(["T"], [[10.0 * tick, 2.0]], [[1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C"],
    [[3.0 * tick, 3.0], [17.0 * tick, 1.0], [17.0 * tick * 1.41, 0.5]],
    [[2.0], [2.0], [0.5]],
  ).unwrap()
  let z = output_radial(d, 0, r, VRS).unwrap()
  near(z.factor, 2.0)
  near(z.weights[1], 0.5)
}

///|
test "a binary subdivision cannot remove an attainable decimal projection" {
  let v = 3.0 * 0.1
  let d = Dataset::new(["one", "two"], [[1.0], [2.0]], [[0.2, v], [0.2, v]]).unwrap()
  // A weight of 0.40000000000000008 meets both literal decimal bounds.
  // Rounding B down in y1 only would make the problem infeasible.
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [[0.05, 0.675], [v, 0.05]]).unwrap()
  for mode in [VRS, NIRS, CRS, NDRS] {
    for refine in [false, true] {
      let results = evaluate(d, r, mode, refine~)
      for i, expected in [1.0, 0.5] {
        let row = results[i].unwrap()
        near(row.factor, expected)
        near(row.weights[0], 0.4)
        near(row.weights[1], 0.6)
      }
    }
  }
}

///|
test "an exact half-unit copy does not change an interpolated output benchmark" {
  for
    (a, b, limit) in [
      (0.2, 12.0 * 0.1, 0.7),
      (0.0002, 24.0 * 0.0001, 0.0013),
      (0.0002, 34.0 * 0.0001, 0.0018),
    ] {
    for copy in [false, true] {
      fn pair(x : Double, y : Double) -> Array[Double] {
        if copy {
          [x, y, x / 2.0]
        } else {
          [x, y]
        }
      }
      let x = [pair(a, 3.0), pair(b, 1.0), pair(limit, 2.0)]
      let d = Dataset::new(["A", "B", "T"], x, [[2.0], [2.0], [1.0]]).unwrap()
      let t = Dataset::new(["T"], [x[2]], [[1.0]]).unwrap()
      let r = Dataset::new(["A", "B"], [x[0], x[1]], [[2.0], [2.0]]).unwrap()
      for refine in [false, true] {
        let p = evaluate(d, d, VRS, output=true, refine~)
        let summary = summarize(p, output=true).unwrap()
        assert_eq(summary.rows[2].unit, "T")
        assert_eq(summary.rows[2].rank, 3)
        near(summary.rows[2].score, 0.5)
        for z in [p[2], evaluate(t, r, VRS, output=true, refine~)[0]] {
          let row = z.unwrap()
          near(row.factor, 2.0)
          near(row.weights[0], 0.5)
          near(row.weights[1], 0.5)
          near(row.projected_outputs[0], 2.0)
        }
      }
      let gx = Array::make(x[2].length(), 0.0)
      near(directional(d, 2, d, VRS, gx, [1.0]).unwrap().distance, 1.0)
      near(additive(d, 2, d, VRS).unwrap().normalized_gain, 1.0)
    }
  }
}

///|
test "an independent half-unit witness survives an unused peer and a redundant axis" {
  for (area, level, rank) in [(3.0, 1.0, 3), (2.9, 1.0, 3), (4.0, 3.0, 4)] {
    for copy in [false, true] {
      fn pair(x : Double, y : Double) -> Array[Double] {
        if copy {
          [x, y, x / 2.0]
        } else {
          [x, y]
        }
      }
      let xs = [
        pair(0.05, 3.0),
        pair(3.0 * 0.05, 1.0),
        pair(0.0625, area),
        pair(0.1, 2.0),
      ]
      let d = Dataset::new(["A", "B", "C", "T"], xs, [
        [2.0],
        [2.0],
        [level],
        [1.0],
      ]).unwrap()
      let r = Dataset::new(["A", "B", "C"], [xs[0], xs[1], xs[2]], [
        [2.0],
        [2.0],
        [level],
      ]).unwrap()
      let t = Dataset::new(["T"], [xs[3]], [[1.0]]).unwrap()
      for refine in [false, true] {
        let results = evaluate(d, d, VRS, output=true, refine~)
        for z in [results[3], evaluate(t, r, VRS, output=true, refine~)[0]] {
          let row = z.unwrap()
          near(row.factor, 2.0)
          near(row.weights[0], 0.5)
          near(row.weights[1], 0.5)
          near(row.weights[2], 0.0)
          near(row.projected_outputs[0], 2.0)
        }
        let rows = summarize(results, output=true).unwrap().rows
        let u = rows.filter(fn(row) { row.unit == "T" })[0]
        assert_eq(u.rank, rank)
        near(u.score, 0.5)
      }
      let gx = Array::make(xs[0].length(), 0.0)
      near(directional(d, 3, d, VRS, gx, [1.0]).unwrap().distance, 1.0)
      near(additive(d, 3, d, VRS).unwrap().normalized_gain, 1.0)
    }
  }
}

///|
test "a marker on an inactive peer cannot displace the literal target tick" {
  let t = Dataset::new(["T"], [[0.6, 2.0]], [[1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "marker"],
    [[0.5, 3.0], [7.0 * 0.1, 1.0], [0.1, 100.0]],
    [[2.0], [2.0], [0.5]],
  ).unwrap()
  for reference in [r.select([0, 1]).unwrap(), r] {
    let z = evaluate(t, reference, VRS, output=true, refine=true)[0].unwrap()
    near(z.factor, 2.0)
    near(z.weights[0], 0.5)
    near(z.weights[1], 0.5)
  }
}

///|
test "an unused improvement cannot remove the quarter-share output mixture" {
  for quality in [1.0, 1.75, 2.5] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [2.0], [2.0]], [
      [0.2, 3.0],
      [0.4, 1.0],
      [0.25, quality],
      [7.0 * 0.05, 1.5],
    ]).unwrap()
    let t = d.select([3]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for refine in [false, true] {
      let all = evaluate(d, d, VRS, refine~)
      for result in [all[3], evaluate(t, r, VRS, refine~)[0]] {
        let z = result.unwrap()
        near(z.factor, 0.5)
        near(z.weights[0], 0.25)
        near(z.weights[1], 0.75)
        near(z.weights[2], 0.0)
        near(z.projected_inputs[0], 1.0)
      }
      near(
        summarize(all).unwrap().rows.filter(fn(row) { row.unit == "T" })[0].score,
        0.5,
      )
    }
    near(directional(d, 3, d, VRS, [1.0], [0.0, 0.0]).unwrap().distance, 0.5)
    near(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.5)
  }
}

///|
test "improving an interior peer or copying a budget keeps the quarter-share projection" {
  for area in [3.0, 2.875] {
    let rows = [[0.05, 3.0], [3.0 * 0.05, 1.0], [0.0625, area], [0.125, 1.5]]
    for x in [rows, rows.map(fn(row) { [row[0], row[1], row[0] / 2.0] })] {
      let d = Dataset::new(["A", "B", "C", "T"], x, [[2.0], [2.0], [1.0], [1.0]]).unwrap()
      let t = d.select([3]).unwrap()
      let r = d.select([0, 1, 2]).unwrap()
      for refine in [false, true] {
        let all = evaluate(d, d, VRS, output=true, refine~)
        for result in [all[3], evaluate(t, r, VRS, output=true, refine~)[0]] {
          let z = result.unwrap()
          near(z.factor, 2.0)
          near(z.weights[0], 0.25)
          near(z.weights[1], 0.75)
          near(z.weights[2], 0.0)
          near(z.projected_outputs[0], 2.0)
        }
        let row = summarize(all, output=true).unwrap().rows.filter(fn(row) {
            row.unit == "T"
          })[0]
        near(row.score, 0.5)
        assert_eq(row.rank, 3)
      }
    }
  }
}

///|
test "an intermediate observation cannot hide the outer subdivision on a copied axis" {
  for copy in [false, true] {
    let y = [[3.0 * 0.1, 3.0], [0.5, 1.0], [0.4, 2.0], [17.0 * 0.025, 1.75]]
    let x = [[0.05, 3.0], [3.0 * 0.05, 1.0], [0.1, 2.0], [0.0875, 2.25]]
    let names = ["A", "B", "C", "T"]
    let a = Dataset::new(
      names,
      [[1.0], [1.0], [2.0], [2.0]],
      if copy {
        y.map(fn(v) { [v[0], v[1], v[0] / 2.0] })
      } else {
        y
      },
    ).unwrap()
    let b = Dataset::new(
      names,
      if copy {
        x.map(fn(v) { [v[0], v[1], v[0] * 2.0] })
      } else {
        x
      },
      [[2.0], [2.0], [1.0], [1.0]],
    ).unwrap()
    for
      (panel, output, expected, share) in [
        (a, false, 0.5, 0.625),
        (b, true, 2.0, 0.375),
      ] {
      for refine in [false, true] {
        let all = evaluate(panel, panel, VRS, output~, refine~)
        let t = panel.select([3]).unwrap()
        let r = panel.select([0, 1, 2]).unwrap()
        for result in [all[3], evaluate(t, r, VRS, output~, refine~)[0]] {
          let z = result.unwrap()
          near(z.factor, expected)
          near(z.weights[0], 1.0 - share)
          near(z.weights[1], share)
          near(z.weights[2], 0.0)
        }
        let row = summarize(all, output~).unwrap().rows.filter(fn(row) {
            row.unit == "T"
          })[0]
        near(row.score, 0.5)
        assert_eq(row.rank, 3)
      }
    }
  }
}

///|
test "an improved outer peer preserves the old projection on a supported interval" {
  let names = ["A", "B", "C", "T"]
  for improved in [false, true] {
    let a = Dataset::new(names, [[1.0], [1.0], [2.0], [2.0]], [
      [0.1, 3.0],
      [3.0 * 0.1, 1.0],
      [0.05, if improved { 3.1 } else { 3.0 }],
      [3.0 * 0.05, 2.5],
    ]).unwrap()
    let b = Dataset::new(
      names,
      [
        [0.05, 3.0],
        [3.0 * 0.05, 1.0],
        [0.1875, if improved { 0.9 } else { 1.0 }],
        [0.0875, 2.25],
      ],
      [[2.0], [2.0], [1.0], [1.0]],
    ).unwrap()
    for (d, output, share) in [(a, false, 0.25), (b, true, 0.375)] {
      let t = d.select([3]).unwrap()
      let r = d.select([0, 1, 2]).unwrap()
      for refine in [false, true] {
        let all = evaluate(d, d, VRS, output~, refine~)
        for result in [all[3], evaluate(t, r, VRS, output~, refine~)[0]] {
          let z = result.unwrap()
          near(z.factor, if output { 2.0 } else { 0.5 })
          near(z.weights[0], 1.0 - share)
          near(z.weights[1], share)
          near(z.weights[2], 0.0)
          if output {
            near(z.projected_outputs[0], 2.0)
          } else {
            near(z.projected_inputs[0], 1.0)
          }
        }
        let row = summarize(all, output~).unwrap().rows.filter(fn(row) {
            row.unit == "T"
          })[0]
        near(row.score, 0.5)
        // C itself becomes efficient, so T keeps its score but not its rank.
        assert_eq(row.rank, if improved { 4 } else { 3 })
      }
    }
  }
}

///|
test "a fractional marker cannot veto a feasible bracket at a looser budget" {
  let r = Dataset::new(
    ["A", "B", "C", "M"],
    [[3.0 * 0.1, 3.0], [0.9, 1.0], [0.4125, 4.0], [0.01, 100.0]],
    [[2.0], [2.0], [3.0], [0.5]],
  ).unwrap()
  let next = (0.4125.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let d = Dataset::new(["strict", "looser"], [[0.4125, 2.625], [next, 2.625]], [
    [1.0],
    [1.0],
  ]).unwrap()
  for z in evaluate(d, r, VRS, output=true) {
    near(z.unwrap().factor, 2.0)
  }
}

///|
test "a dominated decimal marker cannot hide a measured subdivision" {
  for
    (lo, hi, target, marker) in [
      (0.1, 3.0 * 0.1, 7.0 * 0.025, 0.001),
      (0.05, 3.0 * 0.05, 7.0 * 0.0125, 0.0001),
    ] {
    for v in [0.9 * marker, marker, 1.1 * marker] {
      let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [2.0], [2.0]], [
        [lo, 3.0],
        [hi, 1.0],
        [v, 2.0],
        [target, 2.25],
      ]).unwrap()
      let t = d.select([3]).unwrap()
      let r = d.select([0, 1, 2]).unwrap()
      for refine in [false, true] {
        let all = evaluate(d, d, VRS, refine~)
        for result in [all[3], evaluate(t, r, VRS, refine~)[0]] {
          let z = result.unwrap()
          near(z.factor, 0.5)
          near(z.weights[0], 0.625)
          near(z.weights[1], 0.375)
          near(z.weights[2], 0.0)
          near(z.projected_inputs[0], 1.0)
        }
        let row = summarize(all).unwrap().rows.filter(fn(row) {
            row.unit == "T"
          })[0]
        near(row.score, 0.5)
        assert_eq(row.rank, 3)
      }
      near(directional(d, 3, d, VRS, [1.0], [0.0, 0.0]).unwrap().distance, 0.5)
      near(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.5)
    }
  }
}

///|
test "a dominated fractional output cannot displace an exact midpoint" {
  for unit in [1.0, 0.1, 0.01, 10.0, 100.0] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [2.0], [2.0]], [
      [3.0 * unit, 3.0],
      [11.0 * unit, 1.0],
      [0.01 * unit, 0.5],
      [7.0 * unit, 2.0],
    ]).unwrap()
    let t = d.select([3]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for refine in [false, true] {
      let all = evaluate(d, d, VRS, refine~)
      for result in [all[3], evaluate(t, r, VRS, refine~)[0]] {
        let z = result.unwrap()
        near(z.factor, 0.5)
        near(z.weights[0], 0.5)
        near(z.weights[1], 0.5)
        near(z.weights[2], 0.0)
        near(z.projected_inputs[0], 1.0)
      }
      let row = summarize(all).unwrap().rows.filter(fn(row) { row.unit == "T" })[0]
      near(row.score, 0.5)
      assert_eq(row.rank, 3)
    }
    near(directional(d, 3, d, VRS, [1.0], [0.0, 0.0]).unwrap().distance, 0.5)
    near(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.5)
  }
}

///|
test "an intermediate input on a frontier segment cannot reduce feasible output" {
  for
    (lo, hi, cx, target) in [
      (0.1, 2.9000000000000004, 2.2, 1.1500000000000001),
      (0.05, 0.8500000000000001, 0.65, 0.35000000000000003),
    ] {
    let d = Dataset::new(
      ["A", "B", "C", "T"],
      [[lo, 3.0], [hi, 1.0], [cx, 1.5], [target, 2.25]],
      [[2.0], [2.0], [1.0], [1.0]],
    ).unwrap()
    let t = d.select([3]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for refine in [false, true] {
      for
        result in [
          evaluate(d, d, VRS, output=true, refine~)[3],
          evaluate(t, r, VRS, output=true, refine~)[0],
        ] {
        let z = result.unwrap()
        near(z.factor, 2.0)
        near(z.weights[0], 0.625)
        near(z.weights[1], 0.375)
        near(z.weights[2], 0.0)
        near(z.projected_outputs[0], 2.0)
      }
    }
  }
}

///|
test "binary quarter share survives redundant and slack budgets" {
  // At 3/4 A + 1/4 B the actual binary readings give exactly 1.05 and 7.
  // The decimal spelling of B by itself would push the limit outward.
  for
    extra in [
      [],
      [1.5, 3.9000000000000004, 2.1],
      [1.5, 3.9000000000000004, 5.0],
      [1.5, 3.9, 5.0],
    ] {
    let x = [[0.75, 9.0], [1.9500000000000002, 1.0], [1.05, 7.0]]
    for i, v in extra {
      x[i].push(v)
    }
    let d = Dataset::new(["A", "B", "T"], x, [[2.0], [2.0], [1.0]]).unwrap()
    let r = d.select([0, 1]).unwrap()
    let t = Dataset::new(["T"], [x[2]], [[1.0]]).unwrap()
    for refine in [true, false] {
      let all = evaluate(d, d, VRS, output=true, refine~)
      for z in [all[2], evaluate(t, r, VRS, output=true, refine~)[0]] {
        let a = z.unwrap()
        near(a.factor, 2.0)
        near(a.weights[0], 0.75)
        near(a.weights[1], 0.25)
        near(a.projected_outputs[0], 2.0)
      }
      let row = summarize(all, output=true).unwrap().rows.filter(fn(row) {
          row.unit == "T"
        })[0]
      near(row.score, 0.5)
      assert_eq(row.rank, 3)
    }
    near(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
    near(
      directional(d, 2, d, VRS, Array::make(x[0].length(), 0.0), [1.0]).unwrap().distance,
      1.0,
    )
    assert_true(additive(d, 2, d, VRS).unwrap().normalized_gain >= 1.0)
    let strict = x[2].copy()
    strict[0] = (strict[0].reinterpret_as_int64() - 1L).reinterpret_as_double()
    let cap = Dataset::new(["T"], [strict], [[1.0]]).unwrap()
    assert_true(output_radial(cap, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "adding a fractional observation preserves a doubled micro unit interval" {
  let u = 1.0e-6
  let d = Dataset::new(["T"], [[10.0 * u, 2.0]], [[1.0]]).unwrap()
  for tail in [[1.0e-5, 4.0], [14.0 * u * 1.41, 0.5], [14.0 * u * 1.25, 0.75]] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[6.0 * u, 3.0], [14.0 * u, 1.0], tail],
      [[2.0], [2.0], [0.5]],
    ).unwrap()
    let z = output_radial(d, 0, r, VRS).unwrap()
    near(z.factor, 2.0)
    near(z.weights[1], 0.5)
  }
}

///|
test "improving a zero weight peer cannot destroy a feasible binary section" {
  for cost in [1.0, 0.99, 0.9, 0.5] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [cost], [2.0]], [
      [3.0 * 0.3, 3.0],
      [1.5, 1.0],
      [1.35, 0.5],
      [1.2, 2.0],
    ]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 3, peers, VRS).unwrap()
      near(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(z.weights[2], 0.0)
      near(z.projected_inputs[0], 1.0)
    }
    let row = summarize(evaluate(d, d, VRS)).unwrap().rows.filter(fn(row) {
        row.unit == "T"
      })[0]
    near(row.score, 0.5)
    assert_eq(row.rank, 4)
    let strict = Dataset::new(["T"], [[2.0]], [[1.2000000000000002, 2.0]]).unwrap()
    assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
  for gain in [2.0, 2.01, 3.0] {
    let d = Dataset::new(
      ["A", "B", "C", "T"],
      [[0.75, 9.0], [1.9500000000000002, 1.0], [1.5, 8.0], [1.05, 7.0]],
      [[2.0], [2.0], [gain], [1.0]],
    ).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 3, peers, VRS, output=true).unwrap()
      near(z.factor, 2.0)
      near(z.weights[0], 0.75)
      near(z.weights[1], 0.25)
      near(z.weights[2], 0.0)
      near(z.projected_outputs[0], 2.0)
    }
    let strict = Dataset::new(["T"], [[1.0499999999999998, 7.0]], [[1.0]]).unwrap()
    assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "a unit marker preserves exact midpoints but not a rounded-up demand" {
  for
    (lo, hi, at, above, unit) in [
      (29.0 * 0.1, 31.0 * 0.1, 3.0, 3.0000000000000004, 0.1),
      (69.0 * 0.1, 71.0 * 0.1, 7.0, 7.000000000000001, 0.1),
      (0.05, 0.07, 0.060000000000000005, 0.06000000000000001, 0.01),
    ] {
    let t = Dataset::new(["T", "U"], [[2.0], [2.0]], [[at, 2.0], [above, 2.0]]).unwrap()
    let ab = Dataset::new(["A", "B"], [[1.0], [1.0]], [[lo, 3.0], [hi, 1.0]]).unwrap()
    let abc = Dataset::new(["A", "B", "M"], [[1.0], [1.0], [3.0]], [
      [lo, 3.0],
      [hi, 1.0],
      [unit, 0.5],
    ]).unwrap()
    for r in [ab, abc] {
      near(input_radial(t, 0, r, VRS).unwrap().factor, 0.5)
      assert_true(input_radial(t, 1, r, VRS) is Err(Infeasible))
    }
  }
}

///|
test "a binary midpoint cannot displace the only joint output mixture" {
  for cost in [0.99, 0.9, 0.8] {
    let d = Dataset::new(
      ["A", "B", "C", "D", "T"],
      [[1.0], [1.0], [cost], [0.9], [2.0]],
      [[0.35, 3.0], [2.05, 1.0], [3.0 * 0.3, 0.75], [1.5, 0.5], [1.2, 2.0]],
    ).unwrap()
    let r = d.select([0, 1, 2, 3]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 4, peers, VRS).unwrap()
      near(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(z.weights[2], 0.0)
      near(z.weights[3], 0.0)
      near(z.projected_inputs[0], 1.0)
    }
    let row = summarize(evaluate(d, d, VRS)).unwrap().rows.filter(fn(row) {
        row.unit == "T"
      })[0]
    near(row.score, 0.5)
    assert_eq(row.rank, 5)
  }
}

///|
test "a dominated marker cannot veto the exact joint output midpoint" {
  for marker in [0.09, 0.1, 0.11, 0.01, 0.001] {
    for cost in [2.0, 0.9] {
      let d = Dataset::new(
        ["A", "B", "C", "T"],
        [[1.0], [1.0], [cost], [2.0]],
        [[3.0 * 0.3, 3.0], [1.5, 1.0], [marker, 0.5], [1.2, 2.0]],
      ).unwrap()
      let r = d.select([0, 1, 2]).unwrap()
      for peers in [d, r] {
        let z = radial_refined(d, 3, peers, VRS).unwrap()
        near(z.factor, 0.5)
        near(z.weights[0], 0.5)
        near(z.weights[1], 0.5)
        near(z.weights[2], 0.0)
        near(z.projected_inputs[0], 1.0)
      }
      let row = summarize(evaluate(d, d, VRS)).unwrap().rows.filter(fn(row) {
          row.unit == "T"
        })[0]
      near(row.score, 0.5)
      assert_eq(row.rank, if cost == 2.0 { 3 } else { 4 })
      let strict = Dataset::new(["T"], [[2.0]], [[1.2000000000000002, 2.0]]).unwrap()
      assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
    }
  }
}

///|
test "making a marker nondominated does not remove a joint output midpoint" {
  for quality in [2.99, 3.0, 3.01, 3.1, 3.25] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [2.0], [2.0]], [
      [3.0 * 0.3, 3.0],
      [1.5, 1.0],
      [0.1, quality],
      [1.2, 2.0],
    ]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 3, peers, VRS).unwrap()
      near(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(z.weights[2], 0.0)
      near(z.projected_inputs[0], 1.0)
    }
    let row = summarize(evaluate(d, d, VRS)).unwrap().rows.filter(fn(row) {
        row.unit == "T"
      })[0]
    near(row.score, 0.5)
    assert_eq(row.rank, if quality > 3.0 { 4 } else { 3 })
    let strict = Dataset::new(["T"], [[2.0]], [[1.2000000000000002, 2.0]]).unwrap()
    assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "a cheaper unit marker preserves a feasible three to one input mixture" {
  for
    (hours, area) in [(0.011, 15.0), (0.01, 15.0), (0.009, 15.0), (0.01, 14.9)] {
    let d = Dataset::new(
      ["A", "B", "C", "T"],
      [[0.75, 9.0], [39.0 * 0.05, 1.0], [hours, area], [1.05, 7.0]],
      [[2.0], [2.0], [1.0], [1.0]],
    ).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 3, peers, VRS, output=true).unwrap()
      near(z.factor, 2.0)
      near(z.weights[0], 0.75)
      near(z.weights[1], 0.25)
      near(z.weights[2], 0.0)
      near(z.projected_outputs[0], 2.0)
    }
    let row = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows.filter(fn(
          row,
        ) {
          row.unit == "T"
        },
      )[0]
    near(row.score, 0.5)
    assert_eq(row.rank, 4)
    let strict = Dataset::new(["T"], [[1.0499999999999998, 7.0]], [[1.0]]).unwrap()
    assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "a third output cannot erase the exact midpoint of two offset readings" {
  for quality in [3.0, 3.01, 3.1, 3.25] {
    let d = Dataset::new(["A", "B", "C", "T"], [[1.0], [1.0], [2.0], [2.0]], [
      [0.1 + 0.2, 3.0],
      [1.2 - 0.3, 1.0],
      [0.1, quality],
      [0.6, 2.0],
    ]).unwrap()
    let r = d.select([0, 1, 2]).unwrap()
    for peers in [d, r] {
      let z = radial_refined(d, 3, peers, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.weights[2], 0.0)
      assert_eq(z.projected_inputs[0], 1.0)
    }
    let row = summarize(evaluate(d, d, VRS)).unwrap().rows.filter(fn(row) {
        row.unit == "T"
      })[0]
    assert_eq(row.score, 0.5)
    assert_eq(row.rank, if quality > 3.0 { 4 } else { 3 })
    let strict = Dataset::new(["T"], [[2.0]], [[0.6000000000000001, 2.0]]).unwrap()
    assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "a cheaper third input cannot invalidate a binary midpoint with two offset endpoints" {
  for
    (a, b, t, unit) in [
      (0.29999999999999993, 0.5000000000000001, 0.4, 0.1),
      (0.29000000000000004, 0.8300000000000001, 0.56, 0.01),
    ] {
    for hours in [a, 1.1 * unit, unit, 0.9 * unit] {
      let d = Dataset::new(
        ["A", "B", "C", "T"],
        [[a, 3.0], [b, 1.0], [hours, 6.0], [t, 2.0]],
        [[2.0], [2.0], [1.0], [1.0]],
      ).unwrap()
      let r = d.select([0, 1, 2]).unwrap()
      for peers in [d, r] {
        let z = radial_refined(d, 3, peers, VRS, output=true).unwrap()
        assert_eq(z.factor, 2.0)
        assert_eq(z.weights[0], 0.5)
        assert_eq(z.weights[1], 0.5)
        assert_eq(z.weights[2], 0.0)
        assert_eq(z.projected_outputs[0], 2.0)
      }
      let lower = (t.reinterpret_as_int64() - 1L).reinterpret_as_double()
      let strict = Dataset::new(["T"], [[lower, 2.0]], [[1.0]]).unwrap()
      assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
    }
  }
}

///|
test "cheaper inputs do not change which output combinations are feasible" {
  for hours in [1.6, 1.5] {
    let d = Dataset::new(
      ["A", "B", "C", "D", "T"],
      [[1.0, 2.0], [1.0, 2.0], [hours, 1.0], [1.5, 1.0], [2.0, 3.0]],
      [
        [0.02, 3.0, 2.0],
        [1.18, 1.0, 2.0],
        [0.30000000000000004, 2.0, 3.0],
        [0.8999999999999999, 2.0, 1.0],
        [0.6, 2.0, 2.0],
      ],
    ).unwrap()
    let ab = radial_refined(d, 4, d.select([0, 1]).unwrap(), VRS).unwrap()
    near(ab.factor, 2.0 / 3.0)
    assert_eq(ab.weights[0], 0.5)
    assert_eq(ab.weights[1], 0.5)
    assert_eq(ab.projected_inputs[0], 1.0)
    assert_eq(ab.projected_inputs[1], 2.0)
    // Both pairs can now contribute. With p the total A/B share,
    // minimize max((p+(1-p)*(hours+1.5)/2)/2, (1+p)/3).
    let theta = if hours == 1.6 { 42.0 / 73.0 } else { 4.0 / 7.0 }
    let p = 3.0 * theta - 1.0
    for peers in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let z = radial_refined(d, 4, peers, VRS).unwrap()
      near(z.factor, theta)
      near(z.weights[0], p / 2.0)
      near(z.weights[1], p / 2.0)
      near(z.weights[2], (1.0 - p) / 2.0)
      near(z.weights[3], (1.0 - p) / 2.0)
      near(z.projected_inputs[0], 2.0 * theta)
      near(z.projected_inputs[1], 3.0 * theta)
    }
  }
}

///|
test "extra output cannot remove a feasible input combination on another face" {
  for visits in [1.0, 1.9, 2.0, 2.5, 3.0] {
    let d = Dataset::new(
      ["A", "B", "C", "D", "T"],
      [
        [0.23, 3.0, 2.0],
        [1.37, 1.0, 2.0],
        [0.5999999999999999, 2.0, 3.0],
        [1.0000000000000002, 2.0, 1.0],
        [0.8, 2.0, 2.0],
      ],
      [[4.0, 2.0], [4.0, 2.0], [visits, 4.0], [2.0, 4.0], [2.0, 1.0]],
    ).unwrap()
    for peers in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let z = radial_refined(d, 4, peers, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(z.projected_outputs[0], 4.0)
      assert_eq(z.projected_outputs[1], 2.0)
      let g = directional(d, 4, peers, VRS, [0.0, 0.0, 0.0], [1.0, 1.0]).unwrap()
      assert_eq(g.distance, 1.0)
    }
  }
}

///|
test "a second exact tradeoff cannot displace the first on a shared axis" {
  for (area, quality) in [(10.35, 10.15), (10.25, 10.25)] {
    let x = [
      [0.925, area],
      [2.3, 9.0],
      [0.10000000000000009, 11.0],
      [1.2, 10.0],
    ]
    let y = [
      [0.725, quality],
      [1.6, 9.0],
      [0.19999999999999996, 11.0],
      [0.9, 10.0],
    ]
    let a = Dataset::new(["A", "B", "C", "T"], x, [[1.0], [2.0], [2.0], [1.0]]).unwrap()
    let b = Dataset::new(["A", "B", "C", "T"], [[2.0], [1.0], [1.0], [2.0]], y).unwrap()
    for (d, output) in [(a, true), (b, false)] {
      for r in [d, d.select([0, 1, 2]).unwrap()] {
        let z = radial_refined(d, 3, r, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        near(z.weights[0], 0.0)
        near(z.weights[1], 0.5)
        near(z.weights[2], 0.5)
      }
    }
  }
}

///|
test "improving a peer across a decimal midpoint preserves the binary frontier and rank" {
  for area in [3.1, 3.0, 2.9] {
    let d = Dataset::new(
      ["A", "B", "C", "D", "T"],
      [
        [0.23, area, 2.0],
        [1.37, 1.0, 2.0],
        [0.5999999999999999, 2.0, 3.0],
        [1.0000000000000002, 2.0, 1.0],
        [0.8, 2.0, 2.0],
      ],
      [[1.0], [1.0], [2.0], [2.0], [1.0]],
    ).unwrap()
    let results = evaluate(d, d, VRS, output=true)
    let row = summarize(results, output=true).unwrap().rows.filter(fn(row) {
        row.unit == "T"
      })[0]
    assert_eq(row.rank, 5)
    assert_eq(row.score, 0.5)
    let z = results[4].unwrap()
    near(z.weights[2], 0.5)
    near(z.weights[3], 0.5)
    near(z.projected_outputs[0], 2.0)
    near(
      directional(d, 4, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
}

///|
test "a zero-weight reference cannot lend its input tradeoff to other peers" {
  for x in [0.21250000000000002, 0.21, 0.2] {
    let d = Dataset::new(
      ["A", "B", "C", "T"],
      [
        [x, 12.0, 2.0],
        [0.775, 9.0, 1.0],
        [0.025000000000000026, 11.0, 1.0],
        [0.4, 10.0, 1.0],
      ],
      [[3.0], [2.0], [2.0], [1.0]],
    ).unwrap()
    // Equipment excludes A, area requires B >= C. The least possible
    // hours of B/C exceed 0.4 in both decimal and binary coordinates.
    for r in [d.select([0, 1, 2]).unwrap(), d.select([2, 1]).unwrap()] {
      assert_true(output_radial(d, 3, r, VRS) is Err(Infeasible))
      assert_true(additive(d, 3, r, VRS) is Err(Infeasible))
      assert_true(
        directional(d, 3, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
      )
    }
    let z = radial_refined(d, 3, d, VRS, output=true).unwrap()
    assert_eq(z.factor, 1.0)
    assert_eq(z.weights, [0.0, 0.0, 0.0, 1.0])
    let summary = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap()
    assert_eq(summary.rows.filter(fn(v) { v.unit == "T" })[0].rank, 1)
  }
}

///|
test "a zero-weight reference cannot lend its output tradeoff to other peers" {
  for y in [1.4000152587890624, 1.401, 1.41] {
    let d = Dataset::new(["A", "B", "C", "T"], [[0.5], [1.0], [1.0], [2.0]], [
      [y, 8.0, 1.0],
      [1.384375, 11.0, 2.0],
      [1.4156249999999997, 9.0, 2.0],
      [1.4, 10.0, 2.0],
    ]).unwrap()
    for r in [d.select([0, 1, 2]).unwrap(), d.select([2, 1]).unwrap()] {
      assert_true(input_radial(d, 3, r, VRS) is Err(Infeasible))
      assert_true(additive(d, 3, r, VRS) is Err(Infeasible))
    }
    let z = radial_refined(d, 3, d, VRS).unwrap()
    assert_eq(z.factor, 1.0)
    assert_eq(z.weights, [0.0, 0.0, 0.0, 1.0])
    assert_eq(
      directional(d, 3, d, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.0,
    )
  }
}

///|
test "a subdivision cannot selectively admit a displaced literal midpoint" {
  let t = Dataset::new(["T"], [[0.054000000000000006, 2.0]], [[1.0]]).unwrap()
  for x in [0.019000000000000003, 0.001] {
    let r = Dataset::new(
      ["A", "B", "C"],
      [[0.019000000000000003, 3.0], [0.08900000000000001, 1.0], [x, 6.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    assert_true(output_radial(t, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "implicit tradeoffs retain original weight indices at the panel limit" {
  // 63 x 64 distinct pairs, more than fit in a dense tableau. The last
  // reference has a different budget; it cannot help reach output 2.
  let r = Dataset::new(
    Array::makei(128, fn(i) { i.to_string() }),
    Array::makei(128, fn(i) {
      if i < 63 {
        [2.3, 9.0]
      } else if i < 127 {
        [0.10000000000000009, 11.0]
      } else {
        [0.925, 10.35]
      }
    }),
    Array::makei(128, fn(i) { if i < 127 { [2.0] } else { [1.0] } }),
  ).unwrap()
  let d = Dataset::new(["T"], [[1.2, 10.0]], [[1.0]]).unwrap()
  let z = radial_refined(d, 0, r, VRS, output=true).unwrap()
  assert_eq(z.factor, 2.0)
  assert_eq(z.weights.length(), 128)
  let mut left = 0.0
  let mut right = 0.0
  for i, v in z.weights {
    if i < 63 {
      left += v
    } else {
      right += v
    }
  }
  assert_eq(z.weights[127], 0.0)
  near(left, 0.5)
  near(right, 0.5)
}

///|
test "a better measurement still supports a previously feasible reference share" {
  // The first A and B exactly average to T in binary. A improves; its
  // new intersection with B need no longer have a small denominator.
  for k in [0.5, 1.0, 2.0] {
    for a in [7.999999999999998, 7.999999999999999, 8.0] {
      let d = Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], [
        [k * a, 11.0],
        [k * 8.4, 9.0],
        [k * 8.2, 10.0],
      ]).unwrap()
      let ext = d.select([0, 1]).unwrap()
      let z = radial_refined(d, 2, ext, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      let rows = summarize(evaluate(d, d, VRS)).unwrap().rows
      assert_eq(rows.filter(fn(x) { x.unit == "T" })[0].rank, 3)
      near(
        directional(d, 2, ext, VRS, [1.0], [0.0, 0.0]).unwrap().distance,
        0.5,
      )
    }
    for a in [7.900000000000002, 7.900000000000001, 7.9] {
      let d = Dataset::new(
        ["A", "B", "T"],
        [[k * a, 11.0], [k * 8.7, 9.0], [k * 8.3, 10.0]],
        [[2.0], [2.0], [1.0]],
      ).unwrap()
      let ext = d.select([1, 0]).unwrap()
      let z = output_radial(d, 2, ext, VRS).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      assert_eq(super_efficiency(d, 2, VRS, output=true).unwrap().factor, 2.0)
      near(additive(d, 2, ext, VRS).unwrap().normalized_gain, 1.0)
    }
  }
}

///|
test "three forced peers preserve an exact binary barycenter across changes of units" {
  // Each auxiliary coordinate forces its own peer's weight >= 1/3 for
  // input orientation, <= 1/3 for output. The first coordinate is
  // exactly tight as a sum of three binary64 values at every scale.
  let ids = ["A", "B", "C", "T"]
  for k in [0.5, 1.0, 2.0] {
    let m = [
      [k * 1.442222936747387, 4.0, 1.0, 1.0],
      [k * 1.4309049953912067, 1.0, 4.0, 1.0],
      [k * 1.6268720678614061, 1.0, 1.0, 4.0],
      [k * 1.5, 2.0, 2.0, 2.0],
    ]
    let total = precise(m[0][0]).add(precise(m[1][0])).add(precise(m[2][0]))
    assert_eq(total.compare(precise(m[3][0]).mul(precise(3.0))), 0)
    let di = Dataset::new(ids, [[1.0], [1.0], [1.0], [2.0]], m).unwrap()
    let dout = Dataset::new(ids, m, [[2.0], [2.0], [2.0], [1.0]]).unwrap()
    for (d, output) in [(di, false), (dout, true)] {
      let ext = d.select([2, 0, 1]).unwrap()
      let z = radial_refined(d, 3, ext, VRS, output~).unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      for weight in z.weights {
        near(weight, 1.0 / 3.0)
      }
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      let t = rows.filter(fn(x) { x.unit == "T" })[0]
      assert_eq(t.score, 0.5)
      assert_eq(t.rank, 4)
    }
    // The certificate must not waive the same constraint one ulp away.
    let r = di.select([0, 1, 2]).unwrap()
    let strict = Dataset::new(["T"], [[2.0]], [
      [k * 1.5000000000000002, 2.0, 2.0, 2.0],
    ]).unwrap()
    assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "cyclic binding coordinates use the same three shares in any units" {
  for
    (a, b, c, output) in [
      (1.6308710284044865, 1.2305115806000084, 1.638617390995505, false),
      (1.7683091229739858, 1.4197814752842273, 1.311909401741787, true),
    ] {
    assert_eq(
      precise(a).add(precise(b)).add(precise(c)).compare(precise(4.5)),
      0,
    )
    for n in 0..<4 {
      let m = [[a, b, c], [b, c, a], [c, a, b], [1.5, 1.5, 1.5]].map(fn(row) {
        row.mapi(fn(j, v) {
          if j >= n {
            v
          } else if output {
            v / 2.0
          } else {
            v * 2.0
          }
        })
      })
      let ids = ["A", "B", "C", "T"]
      let d = if output {
        Dataset::new(ids, m, [[2.0], [2.0], [2.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [1.0], [2.0]], m).unwrap()
      }
      let ext = d.select([1, 2, 0]).unwrap()
      let z = radial_refined(d, 3, ext, VRS, output~).unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      for w in z.weights {
        near(w, 1.0 / 3.0)
      }
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      let t = rows.filter(fn(x) { x.unit == "T" })[0]
      assert_eq(t.rank, 4)
      assert_eq(t.score, 0.5)
    }
  }
}

///|
test "one decimal peer does not invalidate simultaneous raw constraints" {
  for
    (a, b, c) in [
      (1.4690950046087932, 1.4309049953912067, 1.6),
      (1.1804084484073178, 1.4195915515926822, 1.9),
    ] {
    assert_eq(
      precise(a).add(precise(b)).add(precise(c)).compare(precise(4.5)),
      0,
    )
    for k in [0.5, 1.0, 2.0] {
      let m = [
        [a * k, 4.0, 1.0, 1.0],
        [b * k, 1.0, 4.0, 1.0],
        [c * k, 1.0, 1.0, 4.0],
      ]
      let ids = ["A", "B", "C"]
      let di = Dataset::new(ids, [[1.0], [1.0], [1.0]], m).unwrap()
      let dout = Dataset::new(ids, m, [[2.0], [2.0], [2.0]]).unwrap()
      let t = [[k * 1.5, 2.0, 2.0, 2.0]]
      let zi = input_radial(
        Dataset::new(["T"], [[2.0]], t).unwrap(),
        0,
        di,
        VRS,
      ).unwrap()
      let zo = output_radial(
        Dataset::new(["T"], t, [[1.0]]).unwrap(),
        0,
        dout,
        VRS,
      ).unwrap()
      assert_eq(zi.factor, 0.5)
      assert_eq(zo.factor, 2.0)
      for w in zi.weights + zo.weights {
        near(w, 1.0 / 3.0)
      }
      let harder = [[k * 1.5000000000000002, 2.0, 2.0, 2.0]]
      let smaller = [[k * 1.4999999999999998, 2.0, 2.0, 2.0]]
      assert_true(
        input_radial(Dataset::new(["T"], [[2.0]], harder).unwrap(), 0, di, VRS)
        is Err(Infeasible),
      )
      assert_true(
        output_radial(
          Dataset::new(["T"], smaller, [[1.0]]).unwrap(),
          0,
          dout,
          VRS,
        )
        is Err(Infeasible),
      )
    }
  }
}

///|
test "a forced zero peer cannot erase a literal decimal solution" {
  for
    (a, t, output) in [
      (0.8352324, 1.3676162, false),
      (0.4070044, 1.1535022, true),
    ] {
    for extra in [1.7, 1.7654321] {
      let ids = ["A", "B", "P", "T"]
      let fixed = [
        [a, 11.0, 2.0],
        [1.9, 9.0, 2.0],
        [extra, 10.0, if output { 3.0 } else { 1.0 }],
        [t, 10.0, 2.0],
      ]
      let d = if output {
        Dataset::new(ids, fixed, [[2.0], [2.0], [3.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [0.5], [2.0]], fixed).unwrap()
      }
      for refs in [[0, 1], [0, 1, 2]] {
        let r = d.select(refs).unwrap()
        let sol = radial_refined(d, 3, r, VRS, output~).unwrap()
        assert_eq(sol.factor, if output { 2.0 } else { 0.5 })
        near(sol.weights[0], 0.5)
        near(sol.weights[1], 0.5)
        if refs.length() == 3 {
          assert_eq(sol.weights[2], 0.0)
        }
      }
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      assert_eq(rows.filter(fn(x) { x.unit == "T" })[0].rank, 4)
    }
  }
}

///|
test "an off-grid bound with two simple readings preserves a three-way certificate" {
  for k in [0.5, 1.0, 2.0] {
    let m = [
      [1.3129185752445278 * k, 4.0, 1.0, 1.0],
      [1.25 * k, 1.0, 4.0, 1.0],
      [1.75 * k, 1.0, 1.0, 4.0],
      [1.4376395250815093 * k, 2.0, 2.0, 2.0],
    ]
    let ids = ["A", "B", "C", "T"]
    let di = Dataset::new(ids, [[1.0], [1.0], [1.0], [2.0]], m).unwrap()
    let dout = Dataset::new(ids, m, [[2.0], [2.0], [2.0], [1.0]]).unwrap()
    for (d, output) in [(di, false), (dout, true)] {
      let r = d.select([2, 1, 0]).unwrap()
      let z = radial_refined(d, 3, r, VRS, output~).unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      for w in z.weights {
        near(w, 1.0 / 3.0)
      }
      near(
        additive(d, 3, r, VRS).unwrap().normalized_gain,
        if output {
          1.0
        } else {
          0.5
        },
      )
      assert_true(
        radial_refined(d, 3, r, VRS, output~, budget=z.iterations - 1)
        is Err(IterationLimit),
      )
    }
  }
}

///|
test "optimistic bounds must be certified by one complete row, not the cheaper endpoints" {
  // Either x+3y or 3x+y must fit in 3. (1,1) only satisfies the
  // optimistic bound x+y. With max x+2y the second row wins.
  let rows = [[1.0, 3.0], [1.0, 0.0], [0.0, 1.0]].map(fn(row) {
    row.map(precise)
  })
  let rhs = [3.0, 1.0, 1.0].map(precise)
  let alternatives = [(0, [3.0, 1.0].map(precise))]
  let z = solve_model(rows, rhs, [1.0, 2.0], 1000, alternatives~).unwrap()
  near(z.objective, 8.0 / 3.0)
  near(z.values[0], 2.0 / 3.0)
  near(z.values[1], 1.0)
  assert_true(
    solve_model(rows, rhs, [1.0, 2.0], z.iterations - 1, alternatives~)
    is Err(IterationLimit),
  )
  rows.push([-1.0, -1.0].map(precise))
  rhs.push(precise(-2.0))
  assert_true(
    solve_model(rows, rhs, [1.0, 2.0], 1000, alternatives~) is Err(Infeasible),
  )
}

///|
test "a joint binary barycenter survives adding a less efficient copy of the bound" {
  for
    (a, b, c, t, output) in [
      (0.1499999999999999, 2.23, 2.12, 1.5, false),
      (0.6900000000000002, 1.72, 2.09, 1.5, true),
      (1.1199999999999999, 1.22, 2.16, 1.5, false),
      (1.1900000000000002, 1.18, 2.13, 1.5, true),
      (0.7900000000000005, 1.03, 2.68, 1.5000000000000002, false),
      (0.7500000000000008, 0.93, 2.82, 1.5000000000000002, true),
    ] {
    assert_eq(
      precise(a)
      .add(precise(b))
      .add(precise(c))
      .compare(precise(t).mul(precise(3.0))),
      0,
    )
    for
      p in [
        1.8, 1.7654321, 0.75, 0.7500000000000001, 2.3000000000000003, 2.5000000000000004,
      ] {
      // The sum of the last three columns forces P's weight to zero;
      // each of those columns now pins one share at a third.
      let h = if output { 4.0 } else { 1.0 }
      let fixed = [
        [a, 4.0, 1.0, 1.0],
        [b, 1.0, 4.0, 1.0],
        [c, 1.0, 1.0, 4.0],
        [p, h, h, h],
        [t, 2.0, 2.0, 2.0],
      ]
      let ids = ["A", "B", "C", "P", "T"]
      let d = if output {
        Dataset::new(ids, fixed, [[2.0], [2.0], [2.0], [3.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [1.0], [0.5], [2.0]], fixed).unwrap()
      }
      let padded = if output {
        Dataset::new(["A", "B", "C", "P", "Z"], fixed, [
          [2.0],
          [2.0],
          [2.0],
          [3.0],
          [0.5],
        ]).unwrap()
      } else {
        Dataset::new(
          ["A", "B", "C", "P", "Z"],
          [[1.0], [1.0], [1.0], [0.5], [4.0]],
          fixed,
        ).unwrap()
      }
      for
        r in [
          d,
          padded,
          d.select([0, 1, 2]).unwrap(),
          d.select([0, 1, 2, 3]).unwrap(),
        ] {
        let z = radial_refined(d, 4, r, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        for i, w in z.weights {
          near(w, if i < 3 { 1.0 / 3.0 } else { 0.0 })
        }
      }
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      assert_eq(rows.filter(fn(row) { row.unit == "T" })[0].rank, 5)
    }
  }
}

///|
test "decimal certificates at simple and uncalibrated bounds survive binary shifts" {
  for
    (a, b, t, output) in [
      (0.6297842528884908, 1.9, 1.2648921264442454, false),
      (0.9153057699326731, 1.7743636535014013, 1.3448347117170372, true),
      (0.444913081142991, 2.555086918857009, 1.5, false),
      (0.817293864006017, 2.182706135993983, 1.5, true),
    ] {
    for k in [0.125, 0.5, 1.0, 2.0, 8.0] {
      let ids = ["A", "B", "T"]
      // A declared conversion retains its original decimal evidence.
      // The same doubles supplied as a new table have no such history.
      let fixed = [[a, 11.0], [b, 9.0], [t, 10.0]]
      let d = if output {
        Dataset::new(ids, fixed, [[2.0], [2.0], [1.0]])
        .unwrap()
        .rescale([k, 1.0], [1.0])
        .unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [2.0]], fixed)
        .unwrap()
        .rescale([1.0], [k, 1.0])
        .unwrap()
      }
      let raw = Dataset::new(ids, d.xs, d.ys).unwrap()
      let bare = radial_refined(
        raw,
        2,
        raw.select([1, 0]).unwrap(),
        VRS,
        output~,
      )
      let gap = decimal_measurement(a * k)
        .add(decimal_measurement(b * k))
        .sub(decimal_measurement(t * k).mul(precise(2.0)))
      let binary = precise(a * k)
        .add(precise(b * k))
        .sub(precise(t * k).mul(precise(2.0)))
      assert_true(if output { binary.sign() > 0 } else { binary.sign() < 0 })
      if (if output { gap.sign() > 0 } else { gap.sign() < 0 }) {
        assert_true(bare is Err(Infeasible))
        assert_eq(
          radial_refined(raw, 2, raw, VRS, output~).unwrap().factor,
          1.0,
        )
      } else {
        assert_eq(bare.unwrap().factor, if output { 2.0 } else { 0.5 })
      }
      let r = d.select([1, 0]).unwrap()
      let z = radial_refined(d, 2, r, VRS, output~).unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      assert_eq(z.weights, [0.5, 0.5])
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      assert_eq(rows.filter(fn(row) { row.unit == "T" })[0].rank, 3)
      let strict = ((t * k).reinterpret_as_int64() +
      (if output { -1L } else { 1L })).reinterpret_as_double()
      let harder = if output {
        Dataset::new(["U"], [[strict, 10.0]], [[1.0]]).unwrap()
      } else {
        Dataset::new(["U"], [[2.0]], [[strict, 10.0]]).unwrap()
      }
      assert_true(radial_refined(harder, 0, r, VRS, output~) is Err(Infeasible))
    }
  }
}

///|
test "a finer subdivision cannot overwrite a displaced coarse decimal cap" {
  for
    (a, b, t, u) in [
      (1.7000000000000002, 5.500000000000001, 3.6000000000000005, 0.1),
      (
        0.0028000000000000004, 0.009200000000000002, 0.006000000000000001, 0.0001,
      ),
      (
        0.0014000000000000002, 0.004600000000000001, 0.0030000000000000005, 0.0001,
      ),
    ] {
    let d = Dataset::new(["T"], [[t, 2.0]], [[1.0]]).unwrap()
    for x in [a, u] {
      let r = Dataset::new(["A", "B", "C"], [[a, 3.0], [b, 1.0], [x, 6.0]], [
        [2.0],
        [2.0],
        [1.0],
      ]).unwrap()
      // If the displaced cap is infeasible, a stricter tick must not
      // pick up a finer subdivision available only at that tick.
      let strict = (t.reinterpret_as_int64() - 1L).reinterpret_as_double()
      let tight = Dataset::new(["S"], [[strict, 2.0]], [[1.0]]).unwrap()
      assert_true(output_radial(tight, 0, r, VRS) is Err(Infeasible))
      assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
      let relaxed = (t.reinterpret_as_int64() + 1L).reinterpret_as_double()
      let loose = Dataset::new(["U"], [[relaxed, 2.0]], [[1.0]]).unwrap()
      assert_eq(output_radial(loose, 0, r, VRS).unwrap().factor, 2.0)
    }
  }
}

///|
test "an unused half-bound peer cannot erase a three-way supporting face" {
  for output in [false, true] {
    let ids = ["A", "B", "C", "P", "T"]
    // Two margins force two shares to be at least a third. Only the
    // third original peer can fill the remainder at the cost/load bound.
    let d = if output {
      Dataset::new(
        ids,
        [
          [0.6000000000000001, 4.0, 4.0],
          [1.21, 4.0, 1.0],
          [2.69, 1.0, 4.0],
          [0.75, 4.0, 4.0],
          [1.5, 3.0, 3.0],
        ],
        [[2.0], [2.0], [2.0], [3.0], [1.0]],
      ).unwrap()
    } else {
      Dataset::new(ids, [[1.0], [1.0], [1.0], [0.5], [2.0]], [
        [0.5999999999999999, 4.0, 1.0],
        [1.3, 1.0, 4.0],
        [2.6, 1.0, 1.0],
        [0.75, 1.0, 1.0],
        [1.5, 2.0, 2.0],
      ]).unwrap()
    }
    for r in [d.select([0, 1, 2]).unwrap(), d.select([0, 1, 2, 3]).unwrap(), d] {
      let z = radial_refined(d, 4, r, VRS, output~).unwrap()
      assert_eq(z.factor, if output { 2.0 } else { 0.5 })
      for i, w in z.weights {
        near(w, if i < 3 { 1.0 / 3.0 } else { 0.0 })
      }
    }
    let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
    let last = rows.filter(fn(row) { row.unit == "T" })[0]
    assert_eq(last.rank, 5)
    assert_eq(last.score, 0.5)
  }
}

///|
test "two-axis measured sections retain their interpolation when a third peer is present" {
  let r = Dataset::new(
    ["A", "B", "C", "M"],
    [[0.2, 3.0], [0.6000000000000001, 1.0], [0.575, 4.0], [0.1, 100.0]],
    [[2.0], [2.0], [3.0], [0.5]],
  ).unwrap()
  for x in [0.575, 0.5750000000000001, 0.5750000000000002] {
    let d = Dataset::new(["T"], [[x, 1.125]], [[1.0]]).unwrap()
    near(output_radial(d, 0, r, VRS).unwrap().factor, 2.0)
  }
  let d = Dataset::new(
    ["A", "B", "T", "C"],
    [
      [0.025, 3.0],
      [0.07500000000000001, 1.0],
      [0.043750000000000004, 2.25],
      [0.0375, 2.5],
    ],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  for peers in [d.select([0, 1, 2]).unwrap(), d] {
    assert_eq(output_radial(d, 2, peers, VRS).unwrap().factor, 2.0)
  }
}

///|
test "joint binary boundary survives several displaced endpoints and exact unit changes" {
  for output in [false, true] {
    for scale in [1.0, 0.5, 1.0 / 512.0] {
      let ids = ["A", "B", "C", "P", "Z", "T"]
      // The first three observations sum to exactly three times T in
      // binary. Both other coordinates bind at the equal-weight solution.
      let d = if output {
        Dataset::new(
          ids,
          [
            [0.8699999999999999 * scale, 4.0, 4.0],
            [1.0800000000000003 * scale, 4.0, 1.0],
            [2.55 * scale, 1.0, 4.0],
            [2.0 * scale, 4.0, 4.0],
            [1.5 * scale, 3.0, 3.0],
            [1.5 * scale, 3.0, 3.0],
          ],
          [[2.0], [2.0], [2.0], [3.0], [0.5], [1.0]],
        ).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [1.0], [0.5], [4.0], [2.0]], [
          [1.1 * scale, 4.0, 1.0],
          [1.1600000000000001 * scale, 1.0, 4.0],
          [2.2399999999999998 * scale, 1.0, 1.0],
          [1.0 * scale, 1.0, 1.0],
          [1.5 * scale, 2.0, 2.0],
          [1.5 * scale, 2.0, 2.0],
        ]).unwrap()
      }
      for
        r in [
          d.select([0, 1, 2]).unwrap(),
          d.select([0, 1, 2, 3]).unwrap(),
          d.select([0, 1, 2, 3, 4]).unwrap(),
          d,
        ] {
        let z = radial_refined(d, 5, r, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        for i, w in z.weights {
          near(w, if i < 3 { 1.0 / 3.0 } else { 0.0 })
        }
      }
      let internal = d.select([0, 1, 2, 3, 5]).unwrap()
      let rows = summarize(evaluate(internal, internal, VRS, output~), output~).unwrap().rows
      let last = rows.filter(fn(row) { row.unit == "T" })[0]
      assert_eq(last.rank, 5)
      assert_eq(last.score, 0.5)
    }
  }
}

///|
test "a doubled column cannot suppress a witnessed interior tick" {
  let d = Dataset::new(
    ["A", "B", "T", "C"],
    [
      [0.05, 3.0, 0.1],
      [0.8500000000000001, 1.0, 1.7000000000000002],
      [0.15, 2.75, 0.3],
      [0.25, 2.5, 0.5],
    ],
    [[2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  let z = output_radial(d, 2, d, VRS).unwrap()
  assert_eq(z.factor, 2.0)
  near(z.weights[0], 0.875)
  near(z.weights[1], 0.125)
}

///|
test "an isolated product marker cannot replace the three-peer solution" {
  for output in [false, true] {
    for scale in [0.25, 0.5, 1.0, 2.0, 4.0] {
      let ids = ["A", "B", "C", "P", "T"]
      let d = if output {
        Dataset::new(
          ids,
          [
            [0.09000000000000001 * scale, 4.0, 4.0],
            [0.11 * scale, 4.0, 1.0],
            [0.8500000000000001 * scale, 1.0, 4.0],
            [0.01 * scale, 7.0, 7.0],
            [0.35000000000000003 * scale, 3.0, 3.0],
          ],
          [[2.0], [2.0], [2.0], [3.0], [1.0]],
        ).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [1.0], [0.5], [2.0]], [
          [0.45000000000000007 * scale, 4.0, 1.0],
          [0.6900000000000001 * scale, 1.0, 4.0],
          [0.9600000000000001 * scale, 1.0, 1.0],
          [0.1 * scale, 1.0, 1.0],
          [0.7000000000000001 * scale, 2.0, 2.0],
        ]).unwrap()
      }
      for
        r in [d.select([0, 1, 2]).unwrap(), d.select([3, 0, 1, 2]).unwrap(), d] {
        let z = radial_refined(d, 4, r, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        for i, w in z.weights {
          near(
            w,
            if r.names()[i] == "P" || r.names()[i] == "T" {
              0.0
            } else {
              1.0 / 3.0
            },
          )
        }
      }
      let rows = summarize(evaluate(d, d, VRS, output~), output~).unwrap().rows
      let last = rows.filter(fn(row) { row.unit == "T" })[0]
      assert_eq(last.rank, 5)
      assert_eq(last.score, 0.5)
    }
  }
}

///|
test "an added jointly feasible peer can strictly improve the original face" {
  let t = Dataset::new(["T"], [[0.6000000000000001, 3.0, 3.0]], [[1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C", "P"],
    [
      [0.5400000000000001, 4.0, 4.0],
      [0.5799999999999998, 4.0, 1.0],
      [0.6800000000000003, 1.0, 4.0],
      [0.2, 7.0, 7.0],
    ],
    [[2.0], [2.0], [2.0], [3.0]],
  ).unwrap()
  near(
    output_radial(t, 0, r.select([0, 1, 2]).unwrap(), VRS).unwrap().factor,
    2.0,
  )
  // The day and night margins allow P at 1/9, with B and C at 4/9 each.
  let z = output_radial(t, 0, r, VRS).unwrap()
  near(z.factor, 19.0 / 9.0)
  near(z.weights[0], 0.0)
  near(z.weights[1], 4.0 / 9.0)
  near(z.weights[2], 4.0 / 9.0)
  near(z.weights[3], 1.0 / 9.0)
}

///|
test "normalizing close readings must not create a feasible midpoint" {
  // Input 2 needs at least half B. The true upper bound for B from
  // input 1 is only 8/17 in decimal and 9/19 in binary. Dividing all
  // readings by eight then taking their shortest decimals yields 1/2.
  let a = 7.999999999999992
  let b = 8.000000000000009
  let t = 8.0
  for (read, p, q) in [(decimal_measurement, 8.0, 17.0), (precise, 9.0, 19.0)] {
    assert_eq(
      read(t)
      .sub(read(a))
      .mul(precise(q))
      .compare(read(b).sub(read(a)).mul(precise(p))),
      0,
    )
  }
  let d = Dataset::new(["A", "B", "T"], [[a, 3.0], [b, 1.0], [t, 2.0]], [
    [2.0],
    [2.0],
    [1.0],
  ]).unwrap()
  let r = d.select([0, 1]).unwrap()
  for refine in [false, true] {
    assert_true(evaluate(d, r, VRS, output=true, refine~)[2] is Err(Infeasible))
    let results = evaluate(d, d, VRS, output=true, refine~)
    let z = results[2].unwrap()
    assert_eq(z.factor, 1.0)
    assert_eq(z.weights, [0.0, 0.0, 1.0])
    let row = summarize(results, output=true).unwrap().rows.filter(fn(w) {
        w.unit == "T"
      })[0]
    assert_eq(row.rank, 1)
    assert_eq(row.score, 1.0)
  }
  assert_true(additive(d, 2, r, VRS) is Err(Infeasible))
  assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
  assert_true(directional(d, 2, r, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible))
  assert_eq(directional(d, 2, d, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 0.0)
}

///|
test "a close but unused observation cannot remove a shifted two-peer certificate" {
  for
    (a, b, t, out) in [
      (0.6297842528884908, 1.9, 1.2648921264442454, false),
      (0.9153057699326731, 1.7743636535014013, 1.3448347117170372, true),
    ] {
    assert_eq(
      decimal_measurement(a)
      .add(decimal_measurement(b))
      .compare(decimal_measurement(t).mul(precise(2.0))),
      0,
    )
    let close = (t.reinterpret_as_int64() + (if out { 2L } else { -2L })).reinterpret_as_double()
    let fixed = [
      [a, 11.0],
      [b, 9.0],
      [close, if out { 11.0 } else { 9.0 }],
      [t, 10.0],
    ]
    let ids = ["A", "B", "P", "T"]
    let d = if out {
      Dataset::new(ids, fixed, [[2.0], [2.0], [3.0], [1.0]])
      .unwrap()
      .rescale([0.125, 1.0], [1.0])
      .unwrap()
    } else {
      Dataset::new(ids, [[1.0], [1.0], [0.5], [2.0]], fixed)
      .unwrap()
      .rescale([1.0], [0.125, 1.0])
      .unwrap()
    }
    let raw = Dataset::new(ids, d.xs, d.ys).unwrap()
    for read in [decimal_measurement, precise] {
      let delta = read(a / 8.0)
        .add(read(b / 8.0))
        .sub(read(t / 8.0).mul(precise(2.0)))
      assert_true(if out { delta.sign() > 0 } else { delta.sign() < 0 })
    }
    for r in [raw.select([0, 1]).unwrap(), raw.select([0, 1, 2]).unwrap()] {
      assert_true(radial_refined(raw, 3, r, VRS, output=out) is Err(Infeasible))
    }
    assert_eq(radial_refined(raw, 3, raw, VRS, output=out).unwrap().factor, 1.0)
    for r in [d.select([0, 1]).unwrap(), d.select([0, 1, 2]).unwrap(), d] {
      let z = radial_refined(d, 3, r, VRS, output=out).unwrap()
      assert_eq(z.factor, if out { 2.0 } else { 0.5 })
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      if r.size() > 2 {
        assert_eq(z.weights[2], 0.0)
      }
    }
  }
}

///|
test "complete reading certificates on different rays keep their entire VRS segment" {
  // In both examples, 3*A+B=6 in decimal, and A+3*C=6 in binary.
  // With a second limit of 10 both plans are tight. The moving
  // coordinates sum to 5 or 23 on this face. No point on the segment
  // can improve radially, and none may lose feasibility either.
  for output in [true, false] {
    let fixed = if output {
      [[0.49, 13.0], [4.53, 1.0], [1.8366666666666667, 9.0]]
    } else {
      [[0.26, 13.0], [5.22, 1.0], [1.9133333333333333, 9.0]]
    }
    let moving = if output {
      [[1.0, 1.0], [13.0, 1.0], [1.0, 5.0]]
    } else {
      [[13.0, 13.0], [1.0, 13.0], [13.0, 9.0]]
    }
    fn panel(
      names : Array[String],
      f : Array[Array[Double]],
      m : Array[Array[Double]],
    ) -> Dataset {
      if output {
        Dataset::new(names, f, m).unwrap()
      } else {
        Dataset::new(names, m, f).unwrap()
      }
    }
    let r = panel(["A", "B", "C"], fixed, moving)
    let shares = [0.0, 0.25, 0.5, 0.75, 1.0]
    let rays = shares.map(fn(t) {
      if output {
        [4.0 - 3.0 * t, 1.0 + 3.0 * t]
      } else {
        [10.0 + 3.0 * t, 13.0 - 3.0 * t]
      }
    })
    let d = panel(["L", "P", "M", "Q", "R"], Array::make(5, [1.5, 10.0]), rays)
    for refine in [false, true] {
      let rows = evaluate(d, r, VRS, output~, refine~)
      for i, t in shares {
        let z = rows[i].unwrap()
        assert_eq(z.factor, 1.0)
        assert_eq(z.weights, [0.75 - 0.5 * t, 0.25 * (1.0 - t), 0.75 * t])
        assert_eq(
          if output {
            z.projected_outputs
          } else {
            z.projected_inputs
          },
          rays[i],
        )
      }
      for row in summarize(rows, output~).unwrap().rows {
        assert_eq(row.rank, 1)
      }
    }
    let ones = [1.0, 1.0]
    let zeros = [0.0, 0.0]
    let (gx, gy) = if output { (zeros, ones) } else { (ones, zeros) }
    for i in 1..<4 {
      assert_eq(additive(d, i, r, VRS).unwrap().normalized_gain, 0.0)
      assert_eq(directional(d, i, r, VRS, gx, gy).unwrap().distance, 0.0)
    }
    let z = radial_refined(d, 2, r.select([2, 0, 1]).unwrap(), VRS, output~).unwrap()
    assert_eq(z.weights, [0.375, 0.5, 0.125])
    assert_true(
      radial_refined(
        d,
        2,
        r.select([2, 0, 1]).unwrap(),
        VRS,
        output~,
        budget=z.iterations - 1,
      )
      is Err(IterationLimit),
    )
    let stricter = if output { 1.4999999999999998 } else { 1.5000000000000002 }
    let strict = panel(["strict"], [[stricter, 10.0]], [rays[2]])
    assert_true(radial_refined(strict, 0, r, VRS, output~) is Err(Infeasible))
  }
}

///|
test "an exponent shift cannot erase the strict excess of a near-bound midpoint" {
  let a = 7.999999998999896
  let b = 8.000000001000105
  for read in [decimal_measurement, precise] {
    assert_true(read(a).add(read(b)).compare(read(16.0)) > 0)
  }
  assert_eq(
    decimal_measurement(a / 8.0)
    .add(decimal_measurement(b / 8.0))
    .compare(precise(2.0)),
    0,
  )
  let d = Dataset::new(["A", "B", "T"], [[a, 3.0], [b, 1.0], [8.0, 2.0]], [
    [2.0],
    [2.0],
    [1.0],
  ]).unwrap()
  let r = d.select([0, 1]).unwrap()
  for refine in [false, true] {
    assert_true(evaluate(d, r, VRS, output=true, refine~)[2] is Err(Infeasible))
    let rows = evaluate(d, d, VRS, output=true, refine~)
    assert_eq(rows[2].unwrap().factor, 1.0)
    assert_eq(rows[2].unwrap().weights, [0.0, 0.0, 1.0])
    assert_eq(
      summarize(rows, output=true).unwrap().rows.filter(fn(w) { w.unit == "T" })[0].rank,
      1,
    )
  }
  assert_true(super_efficiency(d, 2, VRS, output=true) is Err(Infeasible))
  assert_true(additive(d, 2, r, VRS) is Err(Infeasible))
  assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
  assert_true(directional(d, 2, r, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible))
  assert_eq(directional(d, 2, d, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 0.0)
}

///|
test "independent margins cannot displace a complete multiplication grid" {
  // With u in ticks of 0.1, every peer satisfies 3u+2v >= 17.
  // Both limits are strictly below this plane even after relaxing w.
  let x = [[0.1, 7.0, 9.0], [0.5, 1.0, 1.0], [0.4, 5.0, 1.0]]
  let y = [[2.0], [2.0], [2.0]]
  let r = Dataset::new(["A", "B", "C"], x, y).unwrap()
  let v = 3.9999999999999996
  let d = Dataset::new(
    ["A", "B", "C", "D", "E"],
    [x[0], x[1], x[2], [3.0 * 0.1, v, 6.0], [3.0 * 0.1, v, 10.0]],
    [[2.0], [2.0], [2.0], [1.0], [1.0]],
  ).unwrap()
  assert_eq(d.base_grid.x[0].step, Some(0.1))
  for i in [3, 4] {
    for peers in [r, d.select([0, 1, 2]).unwrap(), r.select([2, 0, 1]).unwrap()] {
      assert_true(output_radial(d, i, peers, VRS) is Err(Infeasible))
      assert_true(
        radial_refined(d, i, peers, VRS, output=true) is Err(Infeasible),
      )
      assert_true(additive(d, i, peers, VRS) is Err(Infeasible))
      assert_true(
        directional(d, i, peers, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
      )
    }
    assert_eq(output_radial(d, i, d, VRS).unwrap().factor, 1.0)
    assert_eq(radial_refined(d, i, d, VRS, output=true).unwrap().factor, 1.0)
  }
  let rows = summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows
  for row in rows {
    assert_eq(row.rank, 1)
  }
}

///|
test "exact ticks without an observed unit do not change with a third limit" {
  // All first coordinates including the target are exact products,
  // gcd(2,4,5,3)=1. The first two limits violate 3u+v >= 13.
  let r = Dataset::new(
    ["A", "B", "C"],
    [[0.2, 7.0, 9.0], [0.4, 1.0, 2.0], [0.5, 5.0, 1.0]],
    [[2.0], [2.0], [2.0]],
  ).unwrap()
  for w in [6.0, 10.0] {
    let t = [3.0 * 0.1, 3.9999999999999996, w]
    let single = Dataset::new(["T"], [t], [[1.0]]).unwrap()
    let full = Dataset::new(
      ["P", "A", "B", "C", "T"],
      [[0.1, 10.0, 2.0], [0.2, 7.0, 9.0], [0.4, 1.0, 2.0], [0.5, 5.0, 1.0], t],
      [[1.0], [2.0], [2.0], [2.0], [1.0]],
    ).unwrap()
    for (d, i) in [(single, 0), (full, 4)] {
      assert_true(output_radial(d, i, r, VRS) is Err(Infeasible))
      assert_true(additive(d, i, r, VRS) is Err(Infeasible))
      assert_true(
        directional(d, i, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
      )
    }
  }
}

///|
test "a convex combination of complete three-peer plans retains simultaneous binding margins" {
  // A..C meet all three limits in decimal, D..F meet all three in
  // binary. Each of the six outputs pins one peer's minimum share.
  let x = [
    [1.8736662306267526, 0.78656747537434, 1.8578683947262284],
    [1.8999485066043091, 1.536743714997437, 1.7820512063149476],
    [0.7263852627689383, 2.176688809628223, 0.860080398958824],
    [1.1040010738160986, 0.9057100303577337, 0.7042217549798269],
    [1.8034857961406308, 1.7046877632303934, 0.8937079187837738],
    [1.5925131300432707, 1.889602206411873, 2.9020703262363994],
  ]
  for j in 0..<3 {
    for (start, read) in [(0, decimal_measurement), (3, precise)] {
      assert_eq(
        read(x[start][j])
        .add(read(x[start + 1][j]))
        .add(read(x[start + 2][j]))
        .compare(precise(4.5)),
        0,
      )
    }
  }
  let y = Array::makei(6, fn(i) {
    Array::makei(6, fn(j) { if i == j { 7.0 } else { 1.0 } })
  })
  let r = Dataset::new(["A", "B", "C", "D", "E", "F"], x, y).unwrap()
  let caps = [1.5, 1.5, 1.5]
  let d = Dataset::new(["L", "R", "M"], Array::make(3, caps), [
    [3.0, 3.0, 3.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 3.0, 3.0, 3.0],
    Array::make(6, 2.0),
  ]).unwrap()
  for i in 0..<3 {
    let z = additive(d, i, r, VRS).unwrap()
    assert_eq(z.normalized_gain, 0.0)
    assert_eq(
      directional(d, i, r, VRS, Array::make(3, 0.0), Array::make(6, 1.0)).unwrap().distance,
      0.0,
    )
    assert_eq(radial_refined(d, i, r, VRS, output=true).unwrap().factor, 1.0)
    if i == 2 {
      for w in z.target.weights {
        near(w, 1.0 / 6.0)
      }
      assert_true(
        additive(d, i, r, VRS, budget=z.target.iterations - 1)
        is Err(IterationLimit),
      )
    }
  }
  let strict = Dataset::new(["U"], [[1.4999999999999998, 1.5, 1.5]], [
    Array::make(6, 2.0),
  ]).unwrap()
  assert_true(additive(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "input dominance alone cannot erase a required multi-output binary plan" {
  // The fourth peer cannot meet any of the three required output
  // shares. It changes the input-only frontier from one row to two,
  // but it cannot change the readings of the three required peers.
  let a = 1.311909401741787
  let b = 1.4197814752842273
  let c = 1.7683091229739858
  assert_eq(precise(a).add(precise(b)).add(precise(c)).compare(precise(4.5)), 0)
  let d = Dataset::new(["T"], [[1.5, 2.0]], [[3.0, 3.0, 3.0]]).unwrap()
  let x = [[a, 1.0], [b, 2.0], [c, 3.0]]
  let y = [[7.0, 1.0, 1.0], [1.0, 7.0, 1.0], [1.0, 1.0, 7.0]]
  let base = Dataset::new(["A", "B", "C"], x, y).unwrap()
  let more = Dataset::new(
    ["A", "B", "C", "P"],
    x + [[0.5, 2.0]],
    y + [[1.0, 1.0, 1.0]],
  ).unwrap()
  for r in [base, more, more.select([2, 1, 0]).unwrap()] {
    let z = additive(d, 0, r, VRS).unwrap()
    assert_eq(z.normalized_gain, 0.0)
    for i in 0..<3 {
      near(z.target.weights[i], 1.0 / 3.0)
    }
    assert_eq(
      directional(d, 0, r, VRS, [0.0, 0.0], [1.0, 1.0, 1.0]).unwrap().distance,
      0.0,
    )
    let strict = Dataset::new(["U"], [[1.4999999999999998, 2.0]], [
      [3.0, 3.0, 3.0],
    ]).unwrap()
    assert_true(additive(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "an unobserved unit cannot turn a strictly excessive convex plan into a tie" {
  let a = 1.707317073170732
  let b = 8.292682926829269
  for read in [decimal_measurement, precise] {
    assert_true(read(a).add(read(b)).compare(read(10.0)) > 0)
  }
  assert_eq(
    decimal_measurement(a / 4.0)
    .add(decimal_measurement(b / 4.0))
    .compare(precise(2.5)),
    0,
  )
  let d = Dataset::new(["A", "B", "T"], [[a, 3.0], [b, 1.0], [5.0, 2.0]], [
    [2.0],
    [2.0],
    [1.0],
  ]).unwrap()
  let r = d.select([0, 1]).unwrap()
  assert_true(output_radial(d, 2, r, VRS) is Err(Infeasible))
  assert_true(super_efficiency(d, 2, VRS, output=true) is Err(Infeasible))
  let z = radial_refined(d, 2, d, VRS, output=true).unwrap()
  assert_eq(z.factor, 1.0)
  assert_eq(z.weights, [0.0, 0.0, 1.0])
  assert_true(strongly_efficient(d, 2, z).unwrap())
  assert_eq(additive(d, 2, d, VRS).unwrap().normalized_gain, 0.0)
  assert_eq(directional(d, 2, d, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 0.0)
  for
    row in summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows {
    assert_eq(row.rank, 1)
  }
}

///|
test "a higher price on an unusable tick cannot change input feasibility" {
  // C uses strictly more of both inputs than A. Its output can change
  // global dominance, not the input data. At the least possible share
  // of B the first literal input is already over the cap.
  for
    (a, b, t, c, w) in [
      (1.2000000000000002, 11.2, 5.2, 6.9, 2.0),
      (0.6000000000000001, 6.6, 1.8, 3.8, 1.0),
    ] {
    assert_true(
      decimal_measurement(a)
      .mul(precise(5.0 - w))
      .add(decimal_measurement(b).mul(precise(w)))
      .compare(decimal_measurement(t).mul(precise(5.0))) >
      0,
    )
    let d = Dataset::new(["T"], [[t, 6.0 - w]], [[1.0]]).unwrap()
    for y in [1.0, 2.0, 2.01] {
      let refs = Dataset::new(["A", "B", "C"], [[a, 6.0], [b, 1.0], [c, 6.5]], [
        [2.0],
        [2.0],
        [y],
      ]).unwrap()
      for r in [refs, refs.select([1, 0]).unwrap()] {
        assert_true(
          radial_refined(d, 0, r, VRS, output=true) is Err(Infeasible),
        )
        assert_true(additive(d, 0, r, VRS) is Err(Infeasible))
        assert_true(
          directional(d, 0, r, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible),
        )
      }
    }
  }
}

///|
test "an off-frontier raw observation is not evidence against an existing bracket" {
  let a = [1.2000000000000002, 6.0]
  let b = [11.2, 1.0]
  let d = Dataset::new(["T"], [[5.2, 4.0]], [[1.0]]).unwrap()
  let original = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  let added = Dataset::new(["A", "B", "C"], [a, b, [6.913426351432145, 6.5]], [
    [2.0],
    [2.0],
    [1.0],
  ]).unwrap()
  for r in [original, added, added.select([0, 1]).unwrap()] {
    assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
    assert_true(additive(d, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "a separate bracket of input-only winners cannot overwrite a complete raw plan" {
  let d = Dataset::new(["T"], [[1.5, 2.0]], [[3.0, 3.0, 3.0]]).unwrap()
  for
    (a, b, c) in [
      (1.311909401741787, 1.4197814752842273, 1.7683091229739858),
      (0.6900000000000002, 1.72, 2.09),
    ] {
    assert_eq(
      precise(a).add(precise(b)).add(precise(c)).compare(precise(4.5)),
      0,
    )
    let r = Dataset::new(
      ["A", "B", "C", "P", "Q"],
      [[a, 1.0], [b, 2.0], [c, 3.0], [0.5, 0.75], [2.01, 0.5]],
      [
        [7.0, 1.0, 1.0],
        [1.0, 7.0, 1.0],
        [1.0, 1.0, 7.0],
        [1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
      ],
    ).unwrap()
    // Only A,B,C can supply total output nine. All three shares must
    // equal one third. P and Q are the entire input-only frontier.
    for peers in [r, r.select([0, 1, 2]).unwrap()] {
      let z = additive(d, 0, peers, VRS).unwrap()
      assert_eq(z.normalized_gain, 0.0)
      for i in 0..<3 {
        near(z.target.weights[i], 1.0 / 3.0)
      }
      assert_eq(
        directional(d, 0, peers, VRS, [0.0, 0.0], [1.0, 1.0, 1.0]).unwrap().distance,
        0.0,
      )
    }
  }
}

///|
test "a second bracket of unusable observations cannot reprice the first bracket" {
  for
    (a, b, t, w) in [
      (1.2000000000000002, 11.2, 5.2, 2.0),
      (0.6000000000000001, 6.6, 1.8, 1.0),
    ] {
    let d = Dataset::new(["T"], [[t, 6.0 - w]], [[1.0]]).unwrap()
    for y in [1.0, 2.0, 2.01] {
      // C and D are strictly more costly than A on both inputs.
      // Even if their outputs improve, neither can ease the input caps.
      let r = Dataset::new(
        ["A", "B", "C", "D"],
        [
          [a, 6.0],
          [b, 1.0],
          [1.3141592653589793, 7.0],
          [6.913426351432145, 6.5],
        ],
        [[2.0], [2.0], [y], [y]],
      ).unwrap()
      for p in [r, r.select([1, 0]).unwrap()] {
        assert_true(
          radial_refined(d, 0, p, VRS, output=true) is Err(Infeasible),
        )
        assert_true(additive(d, 0, p, VRS) is Err(Infeasible))
        assert_true(
          directional(d, 0, p, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible),
        )
      }
    }
  }
}

///|
test "every reading subplan must respect the other binding input caps" {
  let a = 0.21
  let b = 1.7791
  let c = 1.0109000000000001
  // The second and third inputs each force one expensive peer to
  // carry at least a third. Neither reading admits even that minimum.
  for read in [decimal_measurement, precise] {
    assert_true(read(a).add(read(b)).add(read(c)).compare(precise(3.0)) > 0)
  }
  let d = Dataset::new(
    ["A", "B", "C", "T"],
    [[a, 4.0, 4.0], [b, 1.0, 4.0], [c, 4.0, 1.0], [1.0, 3.0, 3.0]],
    [[2.0], [2.0], [2.0], [1.0]],
  ).unwrap()
  let r = d.select([0, 1, 2]).unwrap()
  for refine in [false, true] {
    assert_true(evaluate(d, r, VRS, output=true, refine~)[3] is Err(Infeasible))
    let rows = evaluate(d, d, VRS, output=true, refine~)
    let z = rows[3].unwrap()
    assert_eq(z.factor, 1.0)
    assert_eq(z.weights, [0.0, 0.0, 0.0, 1.0])
    if refine {
      assert_true(strongly_efficient(d, 3, z).unwrap())
    }
    for row in summarize(rows, output=true).unwrap().rows {
      assert_eq(row.rank, 1)
    }
  }
  assert_true(super_efficiency(d, 3, VRS, output=true) is Err(Infeasible))
  assert_true(additive(d, 3, r, VRS) is Err(Infeasible))
  assert_eq(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.0)
  assert_true(
    directional(d, 3, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
  )
  assert_eq(
    directional(d, 3, d, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
    0.0,
  )
}

///|
test "an unmarked partial scale needs joint support from its product observations" {
  // C is a product tick, but another required observation is not.
  // A,C alone cannot meet the second cap; A,B fail the third.
  for
    (a, b, c) in [
      (0.23, 1.39, 1.3800000000000001),
      (0.57, 1.3, 1.1300000000000001),
    ] {
    for read in [decimal_measurement, precise] {
      assert_true(read(a).add(read(b)).add(read(c)).compare(precise(3.0)) > 0)
    }
    let r = Dataset::new(
      ["A", "B", "C"],
      [[a, 4.0, 4.0], [b, 1.0, 4.0], [c, 4.0, 1.0]],
      [[2.0], [2.0], [2.0]],
    ).unwrap()
    let d = Dataset::new(
      ["T", "U"],
      [[1.0, 3.0, 3.0], [1.0000000000000002, 3.0, 3.0]],
      [[1.0], [1.0]],
    ).unwrap()
    for peers in [r, r.select([1, 2, 0]).unwrap()] {
      assert_true(output_radial(d, 0, peers, VRS) is Err(Infeasible))
      assert_true(additive(d, 0, peers, VRS) is Err(Infeasible))
      assert_eq(output_radial(d, 1, peers, VRS).unwrap().factor, 2.0)
    }
  }
}

///|
test "strict uncalibrated triples reject independent splits of the same weights" {
  let a = 0.33228272404108583
  let b = 1.641423599367552
  let c = 1.0262936765913622
  for read in [decimal_measurement, precise] {
    assert_true(read(a).add(read(b)).add(read(c)).compare(precise(3.0)) > 0)
  }
  let d = Dataset::new(["T"], [[1.0, 3.0, 3.0]], [[1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B", "C"],
    [[a, 4.0, 4.0], [b, 1.0, 4.0], [c, 4.0, 1.0]],
    [[2.0], [2.0], [2.0]],
  ).unwrap()
  for mode in [VRS, NDRS] {
    assert_true(output_radial(d, 0, r, mode) is Err(Infeasible))
    assert_true(radial_refined(d, 0, r, mode, output=true) is Err(Infeasible))
    assert_true(additive(d, 0, r, mode) is Err(Infeasible))
    assert_true(
      directional(d, 0, r, mode, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
    )
  }
}

///|
test "separating planes with tiny price differences keep a feasible 9/11 output share" {
  // At 2/11 A + 9/11 B the first output is 0.000076 in decimal.
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [4.0e-6, 12.0],
    [9.2e-5, 1.0],
  ]).unwrap()
  for v in [7.599999999999998e-5, 7.599999999999999e-5, 7.6e-5] {
    let d = Dataset::new(["T"], [[2.0]], [[v, 3.0]]).unwrap()
    for refine in [false, true] {
      let z = evaluate(d, r, VRS, refine~)[0].unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[1], 9.0 / 11.0)
    }
    near(additive(d, 0, r, VRS).unwrap().normalized_gain, 0.5)
  }
}

///|
test "changing output units does not overflow the certificate of a midpoint" {
  for k in [1.0, 0.25] {
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
      [0.0012000000000000003 * k, 3.0],
      [0.0016 * k, 1.0],
    ]).unwrap()
    let d = Dataset::new(["T"], [[2.0]], [[0.0014 * k, 2.0]]).unwrap()
    assert_eq(input_radial(d, 0, r, VRS).unwrap().factor, 0.5)
    let z = radial_refined(d, 0, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    near(z.weights[1], 0.5)
  }
}

///|
test "a slack independent tradeoff cannot invalidate a joint binary reading" {
  for
    (x, y, limit) in [
      (
        [[0.6, 3.0, 9.0], [0.7, 1.0, 1.0], [0.6000000000000001, 4.0, 1.0]],
        0.65,
        5.0,
      ),
      (
        [
          [0.07500000000000001, 6.0, 9.0],
          [1.1375, 1.0, 1.0],
          [0.41250000000000003, 7.0, 4.0],
        ],
        0.925,
        2.6,
      ),
    ] {
    let r = Dataset::new(["A", "B", "C"], x, [[2.0], [2.0], [3.0]]).unwrap()
    for v in [limit, 9.0, 12.0] {
      let t = Dataset::new(["T"], [[y, 1.9999999999999998, v]], [[1.0]]).unwrap()
      near(output_radial(t, 0, r, VRS).unwrap().factor, 2.0)
    }
  }
}

///|
test "a product marker cannot suppress an independent binary plan" {
  let d = Dataset::new(["T"], [[1.5, 2.0]], [[3.0, 3.0, 3.0]]).unwrap()
  let a = 1.5524958996989549
  let b = 1.5642731638317993
  let c = 1.3832309364692459
  assert_eq(precise(a).add(precise(b)).add(precise(c)).compare(precise(4.5)), 0)
  let r = Dataset::new(
    ["A", "B", "C", "P", "Q"],
    [[a, 1.0], [b, 2.0], [c, 3.0], [0.30000000000000004, 0.5], [2.1, 0.25]],
    [
      [7.0, 1.0, 1.0],
      [1.0, 7.0, 1.0],
      [1.0, 1.0, 7.0],
      [1.0, 1.0, 1.0],
      [1.0, 1.0, 1.0],
    ],
  ).unwrap()
  for peers in [r, r.select([0, 1, 2]).unwrap()] {
    let z = additive(d, 0, peers, VRS).unwrap()
    assert_eq(z.normalized_gain, 0.0)
    for i in 0..<3 {
      near(z.target.weights[i], 1.0 / 3.0)
    }
    assert_eq(
      directional(d, 0, peers, VRS, [0.0, 0.0], [1.0, 1.0, 1.0]).unwrap().distance,
      0.0,
    )
  }
}

///|
test "reading separators are independent of peer order at a large shadow price" {
  for
    (a, b, c, t, y) in [
      (
        [0.6000000000000001, 6.0, 9.0],
        [5.6000000000000005, 1.0, 1.0],
        [4.35, 7.0, 1.0],
        [4.6000000000000005, 2.0, 2.6],
        2.0,
      ),
      (
        [1.05, 6.0, 9.0],
        [6.05, 1.0, 1.0],
        [4.8, 6.0, 1.0],
        [3.0500000000000003, 4.0, 5.8],
        3.0,
      ),
    ] {
    let d = Dataset::new(["T"], [t], [[1.0]]).unwrap()
    let r = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [y]]).unwrap()
    for
      order in [
        [2, 1, 0],
        [1, 2, 0],
        [1, 0, 2],
        [2, 0, 1],
        [0, 1, 2],
        [0, 2, 1],
      ] {
      let z = radial_refined(d, 0, r.select(order).unwrap(), VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      for k, i in order {
        if i == 2 {
          near(z.weights[k], 0.0)
        }
      }
    }
  }
}

///|
test "a nearly tied output face is unchanged by a redundant scaled coordinate" {
  for
    (a, b, t, u, scale) in [
      (0.006100000000000001, 0.006900000000000002, 0.0065, 0.0001, 16.0),
      (0.0004900000000000002, 0.00051, 0.0005, 1.0e-5, 4.0),
      (0.0005499999999999999, 0.0008500000000000002, 0.0007, 1.0e-5, 1.0),
      (
        1.4000000000000001e-5, 2.3999999999999997e-5, 1.8999999999999994e-5, 1.0e-6,
        4.0,
      ),
      (0.0002800000000000001, 0.00058, 0.00043, 1.0e-5, 4.0),
    ] {
    for duplicate in [false, true] {
      fn row(x : Double, y : Double) -> Array[Double] {
        if duplicate {
          [x, y, x * scale]
        } else {
          [x, y]
        }
      }
      let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [3.0]], [
        row(a, 3.0),
        row(b, 1.0),
        row(u, 0.01),
      ]).unwrap()
      let d = Dataset::new(["T"], [[2.0]], [row(t, 2.0)]).unwrap()
      let z = radial_refined(d, 0, r, VRS).unwrap()
      assert_eq(z.factor, 0.5)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(z.weights[2], 0.0)
    }
  }
}

///|
test "a small cost change on a third peer does not invalidate the two-thirds plan" {
  let d = Dataset::new(["T"], [[2.0]], [[5.2, 5.0]]).unwrap()
  for cost in [1.0, 0.99, 2.0] {
    let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [cost]], [
      [2.4000000000000004, 7.0],
      [10.8, 1.0],
      [11.0, 0.5],
    ]).unwrap()
    let z = radial_refined(d, 0, r, VRS).unwrap()
    near(z.factor, 0.5)
    near(z.weights[0], 2.0 / 3.0)
    near(z.weights[1], 1.0 / 3.0)
    near(z.weights[2], 0.0)
  }
}

///|
test "unmarked adjacent observations share one decimal VRS frontier" {
  // The last three limits lie at 3/10, 5/10 and 7/10 of the decimal
  // interval. Counting binary64 steps would instead give 1/4, 1/2, 3/4.
  let xs = [
    1.00000101, 1.000001010000001, 1.0000010100000003, 1.0000010100000005, 1.0000010100000007,
  ]
  let ids = ["A", "B", "C", "D", "E"]
  for output in [true, false] {
    for extra in [true, false] {
      let fixed = xs.map(fn(x) { if extra { [x, 1.0] } else { [x] } })
      let d = if output {
        Dataset::new(ids, fixed, [[1.0], [11.0], [1.0], [1.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [11.0], [11.0], [11.0], [11.0]], fixed).unwrap()
      }
      let r = Dataset::new(
        ["A", "B"],
        d.inputs()[:2].to_owned(),
        d.outputs()[:2].to_owned(),
      ).unwrap()
      for reference in [r, d] {
        for refine in [true, false] {
          let results = evaluate(d, reference, VRS, output~, refine~)
          let rows = summarize(results, output~).unwrap().rows
          for i, value in [4.0, 6.0, 8.0] {
            let z = results[i + 2].unwrap()
            near(z.factor, if output { value } else { value / 11.0 })
            near(z.weights[1], (value - 1.0) / 10.0)
            let row = rows.filter(fn(row) { row.unit == ids[i + 2] })[0]
            near(row.score, if output { 1.0 / value } else { value / 11.0 })
          }
        }
        let fixed_dir = Array::make(fixed[0].length(), 0.0)
        for i, value in [4.0, 6.0, 8.0] {
          let gain = if output { value - 1.0 } else { (11.0 - value) / 11.0 }
          let z = if output {
            directional(d, i + 2, reference, VRS, fixed_dir, [1.0])
          } else {
            directional(d, i + 2, reference, VRS, [1.0], fixed_dir)
          }
          near(z.unwrap().distance, gain)
          near(
            additive(d, i + 2, reference, VRS).unwrap().normalized_gain,
            gain,
          )
        }
      }
    }
  }
}

///|
test "a midpoint peer can complete a mixed grid under a fourth budget" {
  // Columns two and three force A=C and E=0. Column four limits
  // A+C to (cap-1)/2. B is required, not a witness for its own tick.
  for outsider in [0.07, 0.23750000000000002] {
    let r = Dataset::new(
      ["A", "B", "C", "E"],
      [
        [0.1, 8.0, 2.0, 3.0],
        [0.2, 5.0, 5.0, 1.0],
        [3.0 * 0.1, 2.0, 8.0, 3.0],
        [outsider, 7.0, 4.0, 1.0],
      ],
      [[10.0], [2.0], [10.0], [41.0]],
    ).unwrap()
    for
      (cap, share) in [
        (1.0, 0.0),
        (1.5, 0.25),
        (2.0, 0.5),
        (2.5, 0.75),
        (3.0, 1.0),
      ] {
      let d = Dataset::new(["T"], [[0.2, 5.0, 5.0, cap]], [[1.0]]).unwrap()
      let z = radial_refined(d, 0, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0 + 8.0 * share)
      near(z.weights[0], share / 2.0)
      near(z.weights[1], 1.0 - share)
      near(z.weights[2], share / 2.0)
      near(z.weights[3], 0.0)
      near(
        directional(d, 0, r, VRS, [0.0, 0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0 + 8.0 * share,
      )
    }
    let m = Dataset::new(["M"], [[0.2, 5.0, 5.0, 2.0]], [[4.5]]).unwrap()
    near(output_radial(m, 0, r, VRS).unwrap().factor, 6.0 / 4.5)
    near(
      directional(m, 0, r, VRS, [0.0, 0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0 / 3.0,
    )
    near(additive(m, 0, r, VRS).unwrap().target.projected_outputs[0], 6.0)
  }
}

///|
test "a zero-weight off-grid peer cannot suppress a complete three-way plan" {
  // The last three caps force E=0 and equal weights on A,B,C.
  let r = Dataset::new(
    ["A", "B", "C", "D", "E"],
    [
      [0.1, 8.0, 2.0, 2.0],
      [0.2, 2.0, 8.0, 2.0],
      [3.0 * 0.1, 2.0, 2.0, 8.0],
      [0.2, 4.0, 4.0, 4.0],
      [0.23750000000000002, 1.0, 7.0, 5.0],
    ],
    [[9.0], [9.0], [9.0], [2.0], [70.0]],
  ).unwrap()
  let d = Dataset::new(["T"], [[0.2, 4.0, 4.0, 4.0]], [[1.0]]).unwrap()
  for panel in [r, r.select([0, 1, 2, 3]).unwrap()] {
    let z = radial_refined(d, 0, panel, VRS, output=true).unwrap()
    assert_eq(z.factor, 9.0)
    for i in 0..<3 {
      near(z.weights[i], 1.0 / 3.0)
    }
    near(additive(d, 0, panel, VRS).unwrap().target.projected_outputs[0], 9.0)
  }
}

///|
test "close observers do not disqualify a separate wide binary plan" {
  // Only A,B,C can attain all three minimum outputs, at equal weights.
  // The two extra peers straddle the first budget by one ULP each,
  // but neither is required to certify this much wider intersection.
  let r = Dataset::new(
    ["A", "B", "C", "L", "H"],
    [
      [1.311909401741787, 1.0],
      [1.4197814752842273, 2.0],
      [1.7683091229739858, 3.0],
      [1.4999999999999998, 1.4],
      [1.5000000000000002, 1.2],
    ],
    [
      [7.0, 1.0, 1.0],
      [1.0, 7.0, 1.0],
      [1.0, 1.0, 7.0],
      [2.0, 2.0, 2.0],
      [2.0, 2.0, 2.0],
    ],
  ).unwrap()
  let d = Dataset::new(["T"], [[1.5, 2.0]], [[3.0, 3.0, 3.0]]).unwrap()
  for reference in [r, r.select([2, 1, 0]).unwrap()] {
    let z = additive(d, 0, reference, VRS).unwrap()
    assert_eq(z.normalized_gain, 0.0)
    for i in 0..<3 {
      near(z.target.weights[i], 1.0 / 3.0)
    }
    assert_eq(
      directional(d, 0, reference, VRS, [0.0, 0.0], [1.0, 1.0, 1.0]).unwrap().distance,
      0.0,
    )
    let strict = Dataset::new(["U"], [[1.4999999999999998, 2.0]], [
      [3.0, 3.0, 3.0],
    ]).unwrap()
    assert_true(additive(strict, 0, reference, VRS) is Err(Infeasible))
  }
}

///|
test "a rounded reversible conversion cannot relax an independent narrow budget" {
  // Both binary64 columns round-trip via 3/4. In decimal the first
  // limit permits 1/5 of B, the second 1/4. Relaxing the latter must
  // not change the binding budget, attainable output or ranking.
  let xs = [
    [4.0, 3.0],
    [4.000000000000005, 3.000000000000004],
    [4.000000000000001, 3.000000000000001],
    [4.000000000000001, 4.0],
  ]
  for reverse in [false, true] {
    let fixed = xs.map(fn(row) { if reverse { [row[1], row[0]] } else { row } })
    let d = Dataset::new(["A", "B", "T", "U"], fixed, [
      [1.0],
      [3.0],
      [1.0],
      [1.0],
    ]).unwrap()
    let ab = Dataset::new(["A", "B"], fixed[:2].to_owned(), [[1.0], [3.0]]).unwrap()
    for r in [d, ab] {
      for refine in [true, false] {
        let results = evaluate(d, r, VRS, output=true, refine~)
        for i in [2, 3] {
          let z = results[i].unwrap()
          near(z.factor, 1.4)
          near(z.weights[1], 0.2)
          near(
            directional(d, i, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance,
            0.4,
          )
        }
        let rows = summarize(results, output=true).unwrap().rows
        assert_eq(rows[2].rank, rows[3].rank)
      }
      near(additive(d, 2, r, VRS).unwrap().normalized_gain, 0.4)
    }
  }
}

///|
test "binary exponent shifts cannot merge distinct nearby decimal limits" {
  // B's share is at most min(6/17, 2/7) on the input side and at
  // least max(6/17, 2/7) on the output side. Exponent shifts preserve
  // the bits, but not these decimal fractions. Removing a nonbinding
  // requirement cannot make the optimal plan more expensive.
  for reverse in [false, true] {
    fn pair(a : Double, b : Double) -> Array[Double] {
      if reverse {
        [b, a]
      } else {
        [a, b]
      }
    }
    let caps = [pair(256.0, 1.0), pair(256.00000000000017, 1.0000000000000007)]
    let x = Dataset::new(["A", "B"], caps, [[1.0], [11.0]]).unwrap()
    let y = Dataset::new(["A", "B"], [[1.0], [11.0]], caps).unwrap()
    let t = 256.00000000000006
    let u = 1.0000000000000002
    for loose in [false, true] {
      let ins = pair(if loose { 257.0 } else { t }, u)
      let outs = pair(t, if loose { 0.8 } else { u })
      let a = Dataset::new(["T"], [ins], [[1.0]]).unwrap()
      let b = Dataset::new(["T"], [[11.0]], [outs]).unwrap()
      for refine in [false, true] {
        let p = evaluate(a, x, VRS, output=true, refine~)[0].unwrap()
        let q = evaluate(b, y, VRS, output=false, refine~)[0].unwrap()
        near(p.weights[1], 2.0 / 7.0)
        near(p.factor, 27.0 / 7.0)
        near(q.weights[1], 6.0 / 17.0)
        near(q.factor, 7.0 / 17.0)
      }
    }
  }
}

///|
test "crossing from a full tick to a narrower interval keeps the original plan" {
  let lo = 1.5486977551362853
  let t = 1.5486981423111112
  let hi = 1.5486993038355892
  // The second constraint forces at least one quarter of B. At the
  // wider endpoint the binary combination attains the first cap exactly.
  assert_eq(
    precise(lo)
    .mul(precise(3.0))
    .add(precise(hi))
    .compare(precise(t).mul(precise(4.0))),
    0,
  )
  for cost in [hi, 1.548699303835589, 1.5486993038355887] {
    let d = Dataset::new(["A", "B", "T"], [[lo, 5.0], [cost, 1.0], [t, 4.0]], [
      [2.0],
      [2.0],
      [1.0],
    ]).unwrap()
    for r in [d, d.select([0, 1]).unwrap()] {
      let z = radial_refined(d, 2, r, VRS, output=true).unwrap()
      near(z.factor, 2.0)
      near(z.weights[1], 0.25)
      near(directional(d, 2, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 1.0)
      near(additive(d, 2, r, VRS).unwrap().target.projected_outputs[0], 2.0)
    }
  }
}

///|
test "close hidden peers cannot displace a certified visible input pair" {
  // A and B alone can supply two at the binary midpoint. The extra
  // rows have the same second input as A and cost more on the first.
  for reward in [2.0, 4.0] {
    let d = Dataset::new(
      ["A", "B", "C", "D", "T"],
      [
        [0.6000000000000001, 3.0],
        [1.4, 1.0],
        [0.9999999, 3.0],
        [1.0000001, 3.0],
        [1.0, 2.0],
      ],
      [[2.0], [2.0], [3.0], [reward], [1.0]],
    ).unwrap()
    for r in [d, d.select([0, 1, 2, 3]).unwrap()] {
      let z = radial_refined(d, 4, r, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      near(z.weights[0], 0.5)
      near(z.weights[1], 0.5)
      near(directional(d, 4, r, VRS, [0.0, 0.0], [1.0]).unwrap().distance, 1.0)
      near(additive(d, 4, r, VRS).unwrap().normalized_gain, 1.0)
    }
    assert_eq(
      summarize(evaluate(d, d, VRS, output=true), output=true).unwrap().rows[4].rank,
      5,
    )
  }
}

///|
test "large literal prices and integer minor units give the same infeasible trade" {
  // B's share would have to be both <= 50000000/100000001 and
  // >= 50000001/100000003. The cross products differ by one.
  for k in [1.0, 100.0, 0.5, 2.0] {
    let prices = [
      [2000000.01, 3000000.03],
      [3000000.02, 2000000.0],
      [2500000.01, 2500000.02],
    ]
    let x = prices.map(fn(row) { row.map(fn(v) { v * k }) })
    for read in [decimal_measurement, precise] {
      let upper = read(x[2][0])
        .sub(read(x[0][0]))
        .div(read(x[1][0]).sub(read(x[0][0])))
      let lower = read(x[0][1])
        .sub(read(x[2][1]))
        .div(read(x[0][1]).sub(read(x[1][1])))
      assert_true(upper.compare(lower) < 0)
    }
    let d = Dataset::new(["A", "B", "T"], x, [[2.0], [2.0], [1.0]]).unwrap()
    let r = d.select([1, 0]).unwrap()
    for refine in [true, false] {
      assert_true(
        evaluate(d, r, VRS, output=true, refine~)[2] is Err(Infeasible),
      )
      let results = evaluate(d, d, VRS, output=true, refine~)
      assert_eq(results[2].unwrap().weights, [0.0, 0.0, 1.0])
      let t = summarize(results, output=true).unwrap().rows.filter(fn(w) {
          w.unit == "T"
        })[0]
      assert_eq(t.rank, 1)
      assert_eq(t.score, 1.0)
    }
    assert_true(super_efficiency(d, 2, VRS, output=true) is Err(Infeasible))
    assert_true(additive(d, 2, r, VRS) is Err(Infeasible))
    assert_true(directional(d, 2, r, VRS, [0.0, 0.0], [1.0]) is Err(Infeasible))
  }
}

///|
test "two unusable distant readings cannot remove a certified local quarter" {
  // The third input forces zero mass on L and H. The second forces
  // at least 1/4 B; the original cost attains equality in binary.
  for cost in [1.5486993038355892, 1.548699303835589] {
    let r = Dataset::new(
      ["A", "B", "L", "H"],
      [
        [1.5486977551362853, 5.0, 1.0],
        [cost, 1.0, 1.0],
        [0.8, 6.0, 2.0],
        [2.0, 3.0, 2.0],
      ],
      [[2.0], [2.0], [3.0], [4.0]],
    ).unwrap()
    let d = Dataset::new(["T"], [[1.5486981423111112, 4.0, 1.0]], [[1.0]]).unwrap()
    for reference in [r, r.select([0, 1]).unwrap()] {
      for refine in [true, false] {
        let z = evaluate(d, reference, VRS, output=true, refine~)[0].unwrap()
        assert_eq(z.factor, 2.0)
        near(z.weights[1], 0.25)
        if z.weights.length() > 2 {
          assert_eq(z.weights[2], 0.0)
          assert_eq(z.weights[3], 0.0)
        }
      }
      near(
        directional(d, 0, reference, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      near(additive(d, 0, reference, VRS).unwrap().normalized_gain, 1.0)
    }
    let strict = Dataset::new(["U"], [[1.548698142311111, 4.0, 1.0]], [[1.0]]).unwrap()
    assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
  }
}

///|
test "large literal price does not erase an independently certified three quarters" {
  let a = 2203515.070986624
  let b = 2203517.274503899
  let t = 2203516.72362458
  assert_eq(
    precise(a)
    .add(precise(b).mul(precise(3.0)))
    .compare(precise(t).mul(precise(4.0))),
    0,
  )
  let r = Dataset::new(["A", "B"], [[a, 5.0], [b, 1.0]], [[2.0], [2.0]]).unwrap()
  let d = Dataset::new(
    ["T", "S"],
    [[t, 2.0], [(t.reinterpret_as_int64() - 1L).reinterpret_as_double(), 2.0]],
    [[1.0], [1.0]],
  ).unwrap()
  let z = radial_refined(d, 0, r, VRS, output=true).unwrap()
  assert_eq(z.factor, 2.0)
  assert_eq(z.weights, [0.25, 0.75])
  assert_true(output_radial(d, 1, r, VRS) is Err(Infeasible))
}

///|
test "an excluded off-grid observation cannot change large literal prices" {
  let d = Dataset::new(["T"], [[2500000.01, 2500000.02, 1.0]], [[1.0]]).unwrap()
  for
    extra in [
      [2500000.1111111115, 2500000.1111111115, 2.0],
      [1500000.1111111115, 3500000.1111111115, 2.0],
    ] {
    // A and B are already inconsistent. C exceeds the minimum of
    // the third input and cannot carry any weight under VRS.
    let r = Dataset::new(
      ["A", "B", "C"],
      [[2000000.01, 3000000.03, 1.0], [3000000.02, 2000000.0, 1.0], extra],
      [[2.0], [2.0], [3.0]],
    ).unwrap()
    for reference in [r, r.select([1, 0]).unwrap()] {
      assert_true(output_radial(d, 0, reference, VRS) is Err(Infeasible))
      assert_true(additive(d, 0, reference, VRS) is Err(Infeasible))
      let relaxed = Dataset::new(
        ["U"],
        [[2500000.0100000002, 2500000.02, 1.0]],
        [[1.0]],
      ).unwrap()
      assert_eq(output_radial(relaxed, 0, reference, VRS).unwrap().factor, 2.0)
    }
  }
}

///|
test "an off-grid target cannot combine incompatible large price cuts" {
  // Even the two *binary* cuts miss. Mixing the first binary lower
  // bound with the second decimal upper bound manufactures feasibility.
  let a = [174671.939, 291414.255, 1.0]
  let b = [341440.226, 124645.966, 1.0]
  let t = [258056.08200000002, 208030.111, 1.0]
  for read in [decimal_measurement, precise] {
    let lower = read(t[0]).sub(read(a[0])).div(read(b[0]).sub(read(a[0])))
    let upper = read(a[1]).sub(read(t[1])).div(read(a[1]).sub(read(b[1])))
    assert_true(lower.compare(upper) > 0)
  }
  let all = Dataset::new(["B", "A", "C"], [[1.0], [1.0], [0.5]], [
    b,
    a,
    [258056.08200000002, 210110.41211020807, 0.5],
  ]).unwrap()
  let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [
    t,
    [258056.082, 208030.111, 1.0],
  ]).unwrap()
  for r in [all.select([1, 0]).unwrap(), all] {
    for refine in [true, false] {
      let z = evaluate(d, r, VRS, refine~)
      assert_true(z[0] is Err(Infeasible))
      assert_eq(z[1].unwrap().factor, 0.5)
    }
    assert_true(additive(d, 0, r, VRS) is Err(Infeasible))
    assert_true(
      directional(d, 0, r, VRS, [1.0], [0.0, 0.0, 0.0]) is Err(Infeasible),
    )
  }
}

///|
test "a slack decimal copy cannot turn an infeasible two-fifths share into a feasible one" {
  // The first two coordinates of every external convex combination
  // sum to 27. The copy of the second one cannot bind at either limit.
  let names = ["T", "A", "B"]
  for output in [true, false] {
    let offset = if output { -1L } else { 1L }
    let strict = (14.0.reinterpret_as_int64() + offset).reinterpret_as_double()
    for limit in [strict, 14.0] {
      let columns = [
        [13.0, limit, if output { 0.001 } else { 1.0e-6 }],
        [16.0, 11.0, 0.00011],
        [11.0, 16.0, 0.00016],
      ]
      let d = if output {
        Dataset::new(names, columns, [[1.0], [7.0], [7.0]]).unwrap()
      } else {
        Dataset::new(names, [[7.0], [1.0], [1.0]], columns).unwrap()
      }
      let r = d.select([1, 2]).unwrap()
      for refine in [false, true] {
        let ext = evaluate(d, r, VRS, output~, refine~)[0]
        let rows = evaluate(d, d, VRS, output~, refine~)
        let report = summarize(rows, output~).unwrap()
        if limit == strict {
          assert_true(ext is Err(Infeasible))
          assert_eq(rows[0].unwrap().factor, 1.0)
          assert_eq(report.rows.filter(fn(w) { w.unit == "T" })[0].rank, 1)
        } else {
          near(ext.unwrap().weights[1], 0.6)
          near(rows[0].unwrap().factor, if output { 7.0 } else { 1.0 / 7.0 })
          assert_eq(report.rows.filter(fn(w) { w.unit == "T" })[0].rank, 3)
        }
      }
      if limit == strict {
        let zeros = [0.0, 0.0, 0.0]
        let (gx, gy) = if output { (zeros, [1.0]) } else { ([1.0], zeros) }
        assert_true(super_efficiency(d, 0, VRS, output~) is Err(Infeasible))
        assert_true(additive(d, 0, r, VRS) is Err(Infeasible))
        assert_true(directional(d, 0, r, VRS, gx, gy) is Err(Infeasible))
      }
    }
  }
}

///|
test "a projected product is not a witnessed tick of a loose copy" {
  // A share of at least 3/5 of B costs at least 100, even though
  // 10 * 1e-6 reproduces the inverse conversion of the tighter cap.
  let d = Dataset::new(["T"], [[9.0, 99.99999999999999, 1.0e-5]], [[1.0]]).unwrap()
  let r = Dataset::new(
    ["A", "B"],
    [[12.0, 70.0, 7.0e-6], [7.0, 120.0, 1.2e-5]],
    [[7.0], [7.0]],
  ).unwrap()
  assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
}

///|
test "a copied endpoint that happens to be a unit cannot erase an integer shortfall" {
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [
    [4.0, 10.0, 0.1],
    [1.0, 40.0, 0.4],
  ]).unwrap()
  let d = Dataset::new(["T"], [[7.0]], [[2.0, 30.000000000000004, 0.05]]).unwrap()
  assert_true(input_radial(d, 0, r, VRS) is Err(Infeasible))
}

///|
test "an invented fractional price on a loose copy cannot reprice a decimal quote" {
  let r = Dataset::new(["A", "B"], [[6.0, 0.03, 3.0e-6], [3.0, 0.06, 6.0e-6]], [
    [7.0],
    [7.0],
  ]).unwrap()
  let d = Dataset::new(["T"], [[5.0, 0.039999999999999994, 9.0e-6]], [[1.0]]).unwrap()
  assert_true(output_radial(d, 0, r, VRS) is Err(Infeasible))
}

///|
test "a looser copy still witnesses the complete grid of an exact binary rescaling" {
  for output in [true, false] {
    let (a, b, t, div, num, den) = if output {
      (11.0 * 1.0e-7, 38.0 * 1.0e-7, 29.0 * 1.0e-7, 2.0, 2.0, 3.0)
    } else {
      (1.8, 11.8, 78.0 * 0.1, 4.0, 3.0, 5.0)
    }
    let slack = if output { t * 1.25 } else { t * 0.75 }
    for cap in [t, slack] {
      let rows = [
        [a, den + 1.0, a / div],
        [b, 1.0, b / div],
        [cap, den + 1.0 - num, t / div],
      ]
      let d = if output {
        Dataset::new(["A", "B", "T"], rows, [[2.0], [2.0], [1.0]]).unwrap()
      } else {
        Dataset::new(["A", "B", "T"], [[1.0], [1.0], [2.0]], rows).unwrap()
      }
      for r in [d, d.select([0, 1]).unwrap()] {
        let z = radial_refined(d, 2, r, VRS, output~).unwrap()
        assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        near(z.weights[1], num / den)
      }
    }
  }
}

///|
test "a loose rounded product cannot pay an integer deficit or change ranks" {
  // The first two inputs sum to 8 at every external VRS projection.
  // The last input is slack at both endpoints, whichever way B's
  // decimal price was written.
  for price in [0.7, 7.0 * 0.1] {
    let d = Dataset::new(
      ["A", "B", "T"],
      [[3.0, 5.0, 0.5], [1.0, 7.0, price], [2.0, 5.999999999999999, 2.0]],
      [[7.0], [7.0], [1.0]],
    ).unwrap()
    let r = d.select([0, 1]).unwrap()
    assert_true(output_radial(d, 2, r, VRS) is Err(Infeasible))
    assert_true(super_efficiency(d, 2, VRS, output=true) is Err(Infeasible))
    assert_true(additive(d, 2, r, VRS) is Err(Infeasible))
    assert_true(
      directional(d, 2, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
    )
    let scores = evaluate(d, d, VRS, output=true, refine=true)
    assert_eq(scores[2].unwrap().factor, 1.0)
    assert_eq(
      summarize(scores, output=true).unwrap().rows.filter(fn(w) {
        w.unit == "T"
      })[0].rank,
      1,
    )
  }
}

///|
test "the order of slack product copies cannot decide a quarter share" {
  // A share of at least 1/4 of B costs at least 14 on the original
  // axis. Permuting the two converted prices cannot change this cut.
  for swap in [true, false] {
    for output in [true, false] {
      let bound = if output { 13.999999999999998 } else { 14.000000000000002 }
      for limit in [bound, 14.0] {
        let slack = if output { 10.0 } else { 0.001 }
        let rows = [
          [5.0, 13.0, 1.3, 0.013000000000000001],
          [1.0, 17.0, 1.7000000000000002, 0.017],
          [4.0, limit, slack, slack],
        ]
        if swap {
          for row in rows {
            let v = row[2]
            row[2] = row[3]
            row[3] = v
          }
        }
        let d = if output {
          Dataset::new(["A", "B", "T"], rows, [[7.0], [7.0], [1.0]]).unwrap()
        } else {
          Dataset::new(["A", "B", "T"], [[1.0], [1.0], [7.0]], rows).unwrap()
        }
        for refine in [true, false] {
          let ext = evaluate(
              d,
              d.select([0, 1]).unwrap(),
              VRS,
              output~,
              refine~,
            )[2]
          let same = evaluate(d, d, VRS, output~, refine~)[2].unwrap()
          if limit == bound {
            assert_true(ext is Err(Infeasible))
            assert_eq(same.factor, 1.0)
          } else {
            near(ext.unwrap().weights[1], 0.25)
            near(same.factor, if output { 7.0 } else { 1.0 / 7.0 })
          }
        }
      }
    }
  }
}

///|
test "a slack rounded copy cannot erase a dyadic price gap" {
  // The original price is 2.5 + w_B. The first cap requires w_B >=
  // 1/2 (<= 1/2 in the input-oriented mirror). Even one representable
  // step on the wrong side of 3 must fail, regardless of the copy.
  for output in [true, false] {
    let strict = if output { 2.9999999999999996 } else { 3.0000000000000004 }
    let slack = if output { 0.7000000000000001 } else { 0.125 }
    for cap in [strict, 3.0] {
      let rows = [[3.0, 2.5, 0.25], [1.0, 3.5, 7.0 * 0.05], [2.0, cap, slack]]
      let (x, y) = if output {
        (rows, [[7.0], [7.0], [1.0]])
      } else {
        ([[1.0], [1.0], [7.0]], rows)
      }
      let d = Dataset::new(["A", "B", "T"], x, y).unwrap()
      let t = Dataset::new(["T"], [x[2]], [y[2]]).unwrap()
      let r = Dataset::new(["A", "B"], [x[0], x[1]], [y[0], y[1]]).unwrap()
      let ext = radial_refined(t, 0, r, VRS, output~)
      let same = radial_refined(d, 2, d, VRS, output~).unwrap()
      if cap == strict {
        assert_true(ext is Err(Infeasible))
        assert_eq(same.factor, 1.0)
      } else {
        assert_eq(ext.unwrap().weights[1], 0.5)
        assert_eq(same.factor, if output { 7.0 } else { 1.0 / 7.0 })
      }
    }
  }
}

///|
test "an unmarked interval can admit a binding binary intersection" {
  // The exact binary upper bound on B is 1511157274519 / 5289050460814.
  // It is above the lower bound from input 2, unlike decimal 2/7.
  let t = Dataset::new(["T"], [[7.0e-8, 7.9999999999995]], [[1.0]]).unwrap()
  let r = Dataset::new(["A", "B"], [[6.998e-8, 10.0], [7.005e-8, 3.0]], [
    [9.0],
    [9.0],
  ]).unwrap()
  let z = radial_refined(t, 0, r, VRS, output=true).unwrap()
  assert_eq(z.factor, 9.0)
  assert_eq(z.weights[1], 1511157274519.0 / 5289050460814.0)
  let d = Dataset::new(
    ["T", "A", "B"],
    [[7.0e-8, 7.9999999999995], [6.998e-8, 10.0], [7.005e-8, 3.0]],
    [[1.0], [9.0], [9.0]],
  ).unwrap()
  let results = evaluate(d, d, VRS, output=true, refine=true)
  assert_eq(results[0].unwrap().factor, 9.0)
  assert_eq(
    summarize(results, output=true).unwrap().rows.filter(fn(w) { w.unit == "T" })[0].rank,
    3,
  )
}

///|
test "exact binary fractions keep their cut under rounded slack conversions" {
  // Halving both the quoted prices and the limit cannot turn an
  // unaffordable mixture into a feasible one, in either orientation.
  for div in [2.0, 4.0, 32.0] {
    for output in [true, false] {
      for swap in [true, false] {
        let bound = if output { 13.999999999999998 } else { 14.000000000000002 }
        let slack = if output { 2.0 } else { 0.001 }
        let rows = [
          [5.0, 13.0 / div, 1.3, 0.013000000000000001],
          [1.0, 17.0 / div, 1.7000000000000002, 0.017],
          [4.0, bound / div, slack, slack],
        ]
        if swap {
          for row in rows {
            let v = row[2]
            row[2] = row[3]
            row[3] = v
          }
        }
        let d = if output {
          Dataset::new(["A", "B", "T"], rows, [[7.0], [7.0], [1.0]]).unwrap()
        } else {
          Dataset::new(["A", "B", "T"], [[1.0], [1.0], [7.0]], rows).unwrap()
        }
        let r = d.select([0, 1]).unwrap()
        assert_true(radial_refined(d, 2, r, VRS, output~) is Err(Infeasible))
        assert_eq(radial_refined(d, 2, d, VRS, output~).unwrap().factor, 1.0)
      }
    }
  }
}

///|
test "competing slack conversions cannot promote a displaced decimal quote" {
  // B needs at least 5/7, so the second input costs at least
  // .0017 + .0042 * 5/7 = .0047. Both other prices have slack.
  for swap in [false, true] {
    for cap in [0.004699999999999999, 0.0047] {
      let rows = [
        [8.0, 0.0017, 1.7000000000000002, 1.6999999999999998e-6],
        [1.0, 0.0059, 5.9, 5.899999999999999e-6],
        [3.0, cap, 6.0, 6.0e-6],
      ]
      if swap {
        for row in rows {
          let v = row[2]
          row[2] = row[3]
          row[3] = v
        }
      }
      let r = Dataset::new(["A", "B"], [rows[0], rows[1]], [[7.0], [7.0]]).unwrap()
      let t = Dataset::new(["T"], [rows[2]], [[1.0]]).unwrap()
      let z = radial_refined(t, 0, r, VRS, output=true)
      if cap < 0.0047 {
        assert_true(z is Err(Infeasible))
      } else {
        assert_eq(z.unwrap().factor, 7.0)
      }
    }
  }
}

///|
test "a repeated peer is not a second independent side price" {
  // A and B equally weighted attain (0.4, 1.5) -> 2. Duplicating
  // the cheaper peer cannot replace this trade-off with a singleton.
  let t = Dataset::new(["T"], [[0.4, 2.0]], [[2.0]]).unwrap()
  for ids in [[0, 1], [0, 1, 0], [0, 0, 1], [1, 0, 0, 1]] {
    let names = Array::makei(ids.length(), fn(i) { i.to_string() })
    let xs = ids.map(fn(i) {
      if i == 0 {
        [0.2, 1.0]
      } else {
        [6.0 * 0.1, 2.0]
      }
    })
    let ys = ids.map(fn(i) { if i == 0 { [1.0] } else { [3.0] } })
    let r = Dataset::new(names, xs, ys).unwrap()
    near(additive(t, 0, r, VRS).unwrap().normalized_gain, 0.25)
    near(directional(t, 0, r, VRS, [0.0, 1.0], [0.0]).unwrap().distance, 0.25)
    let d = Dataset::new(["T", ..names], [[0.4, 2.0], ..xs], [[2.0], ..ys]).unwrap()
    near(additive(d, 0, d, VRS).unwrap().normalized_gain, 0.25)
    for output in [true, false] {
      let z = radial_refined(d, 0, d, VRS, output~).unwrap()
      near(z.factor, 1.0)
      near(z.input_slacks[1], 0.5)
      assert_false(strongly_efficient(d, 0, z).unwrap())
    }
  }
}

///|
test "a finer interpolated quote cannot be filled by a rounded inverse unit" {
  // Output 1 permits at most one tenth of B. The resulting maximum
  // of output 2 is .023, not the next representable number. The
  // endpoints have only two decimal places, the bound needs three.
  for limit in [0.023, 0.023000000000000003] {
    for copy in [true, false] {
      let rows = [[11.0, 0.02], [1.0, 0.05], [10.0, limit]]
      if copy {
        rows[0].push(2.0e-6)
        rows[1].push(5.0 * 1.0e-6)
        rows[2].push(1.0e-6)
      }
      let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [rows[0], rows[1]]).unwrap()
      let t = Dataset::new(["T"], [[7.0]], [rows[2]]).unwrap()
      let z = radial_refined(t, 0, r, VRS, output=false)
      if limit > 0.023 {
        assert_true(z is Err(Infeasible))
      } else {
        near(z.unwrap().factor, 1.0 / 7.0)
      }
    }
  }
}

///|
test "relaxing a duplicate input price preserves a decimal frontier mixture and rank" {
  // C has the price of the midpoint in integer units but its second
  // input is strictly more expensive. Only A and B can attain the cap.
  let a = [1.0, 0.5, 5.0]
  let b = [5.0, 0.1, 1.0]
  let c = [3.0, 3.0 * 0.1, 3.0]
  let p = [3.0, 0.3, 3.0]
  let q = [3.0, 0.3, 4.0]
  let r = Dataset::new(["A", "B", "C"], [a, b, c], [[2.0], [2.0], [2.0]]).unwrap()
  let d = Dataset::new(["A", "B", "C", "P", "Q"], [a, b, c, p, q], [
    [2.0],
    [2.0],
    [2.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for row in [p, q] {
    let t = Dataset::new(["T"], [row], [[1.0]]).unwrap()
    let z = output_radial(t, 0, r, VRS).unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights, [0.5, 0.5, 0.0])
    near(
      additive(t, 0, r, VRS).unwrap().normalized_gain,
      1.0 + (row[2] - 3.0) / row[2],
    )
    near(
      directional(t, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
  }
  let rows = evaluate(d, d, VRS, output=true, refine=true)
  for i in [3, 4] {
    assert_eq(rows[i].unwrap().factor, 2.0)
  }
  let ranks = summarize(rows, output=true).unwrap().rows
  assert_eq(
    ranks.filter(fn(x) { x.unit == "P" })[0].rank,
    ranks.filter(fn(x) { x.unit == "Q" })[0].rank,
  )
  let strict = Dataset::new(["U"], [[3.0, 0.29999999999999993, 4.0]], [[1.0]]).unwrap()
  assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "relaxing a duplicate output price preserves the maximum decimal demand" {
  let a = [1.0, 9.0e-6, 9.0]
  let b = [9.0, 1.0e-6, 1.0]
  let c = [5.0, 5.0 * 1.0e-6, 5.0]
  let p = [5.0, 5.0e-6, 5.0]
  let q = [5.0, 5.0e-6, 4.0]
  let r = Dataset::new(["A", "B", "C"], [[1.0], [1.0], [1.0]], [a, b, c]).unwrap()
  let d = Dataset::new(
    ["A", "B", "C", "P", "Q"],
    [[1.0], [1.0], [1.0], [2.0], [2.0]],
    [a, b, c, p, q],
  ).unwrap()
  for row in [p, q] {
    let t = Dataset::new(["T"], [[2.0]], [row]).unwrap()
    let z = input_radial(t, 0, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights, [0.5, 0.5, 0.0])
    near(
      additive(t, 0, r, VRS).unwrap().normalized_gain,
      0.5 + (5.0 - row[2]) / row[2],
    )
    near(
      directional(t, 0, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
  for i in [3, 4] {
    assert_eq(radial_refined(d, i, d, VRS, output=false).unwrap().factor, 0.5)
  }
  let strict = Dataset::new(["U"], [[2.0]], [[5.0, 5.000000000000001e-6, 4.0]]).unwrap()
  assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "a slack converted product keeps the binding price in either column order" {
  // The two rounded coordinates are reversible but not exactly
  // proportional as written decimals. C still cannot replace A and B.
  for
    (output, a, b, c, t, relaxed) in [
      (
        true,
        [12.0, 0.005, 5.0],
        [50.0, 0.0012000000000000001, 1.2000000000000002],
        [31.0, 0.0031000000000000003, 3.1],
        [31.0, 0.0031, 3.1],
        3.2,
      ),
      (
        false,
        [31.0, 0.0037, 3.7],
        [37.0, 0.0031, 3.1],
        [34.0, 0.0034, 3.4000000000000004],
        [34.0, 0.0034000000000000002, 3.4000000000000004],
        3.3000000000000003,
      ),
    ] {
    for swap in [true, false] {
      let side = [a, b, c, t, [t[0], t[1], relaxed]].map(fn(row) {
        if swap {
          [row[0], row[2], row[1]]
        } else {
          row
        }
      })
      let ids = ["A", "B", "C", "P", "Q"]
      let d = if output {
        Dataset::new(ids, side, [[2.0], [2.0], [2.0], [1.0], [1.0]]).unwrap()
      } else {
        Dataset::new(ids, [[1.0], [1.0], [1.0], [2.0], [2.0]], side).unwrap()
      }
      for r in [d, d.select([0, 1, 2]).unwrap()] {
        for i in [3, 4] {
          let z = radial_refined(d, i, r, VRS, output~).unwrap()
          assert_eq(z.factor, if output { 2.0 } else { 0.5 })
        }
      }
    }
  }
}

///|
test "a dominated row cannot split a repeated price into independent restrictions" {
  let h = 7.0 * 0.1
  let a = [0.3, 3.0, 0.3]
  let b = [h, 1.0, h]
  let t = Dataset::new(["T"], [[0.5, 2.0, 0.5]], [[1.0]]).unwrap()
  for u in [[0.3, 3.0, h], [h, 3.0, 0.3]] {
    let r = Dataset::new(["A", "B", "U"], [a, b, u], [[2.0], [2.0], [2.0]]).unwrap()
    let z = output_radial(t, 0, r, VRS).unwrap()
    assert_eq(z.factor, 2.0)
    assert_eq(z.weights, [0.5, 0.5, 0.0])
    assert_eq(additive(t, 0, r, VRS).unwrap().normalized_gain, 1.0)
    assert_eq(
      directional(t, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    let d = Dataset::new(["A", "B", "U", "T"], [a, b, u, [0.5, 2.0, 0.5]], [
      [2.0],
      [2.0],
      [2.0],
      [1.0],
    ]).unwrap()
    assert_eq(radial_refined(d, 3, d, VRS, output=true).unwrap().factor, 2.0)
    // Once A is removed U can participate. Its expensive coordinate
    // still costs h, so neither U nor B can satisfy the target.
    assert_true(
      output_radial(t, 0, r.select([1, 2]).unwrap(), VRS) is Err(Infeasible),
    )
  }
}

///|
test "a dominated row cannot split two copies of a complementary output" {
  let h = 19.0 * 1.0e-6
  let r = Dataset::new(["A", "B", "U"], [[1.0], [1.0], [1.0]], [
    [5.0e-6, 3.0, 3.0],
    [h, 1.0, 1.0],
    [5.0e-6, 1.0, 3.0],
  ]).unwrap()
  for demand in [2.0, 1.5] {
    let t = Dataset::new(["T"], [[2.0]], [[1.2e-5, 2.0, demand]]).unwrap()
    let z = radial_refined(t, 0, r, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    assert_eq(z.weights, [0.5, 0.5, 0.0])
    near(z.output_slacks[2], 2.0 - demand)
    near(
      additive(t, 0, r, VRS).unwrap().normalized_gain,
      0.5 + (2.0 - demand) / demand,
    )
    assert_eq(
      directional(t, 0, r, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
}

///|
test "an inactive peer cannot create a second independent margin for binary readings" {
  // The two identical restrictions on A, B and C are one trade-off.
  // They force a first-input cost of at least 2.40000000000000035e-7
  // in decimal units. U differs from B only by wasting the last input.
  let b = 4.3000000000000007e-7
  let cap = 2.4000000000000003e-7
  let t = Dataset::new(
    ["T", "L"],
    [[cap, 2.0, 2.0], [2.400000000000001e-7, 2.0, 2.0]],
    [[1.0], [1.0]],
  ).unwrap()
  for extra in [false, true] {
    let xs = [[5.0e-8, 3.0, 3.0], [b, 1.0, 1.0], [8.6e-7, 0.5, 0.5]]
    if extra {
      xs.push([b, 1.0, 3.0])
    }
    let n = xs.length()
    let ids = Array::makei(n, fn(i) { i.to_string() })
    let r = Dataset::new(ids, xs, Array::make(n, [2.0])).unwrap()
    assert_true(output_radial(t, 0, r, VRS) is Err(Infeasible))
    assert_true(additive(t, 0, r, VRS) is Err(Infeasible))
    assert_true(
      directional(t, 0, r, VRS, [0.0, 0.0, 0.0], [1.0]) is Err(Infeasible),
    )
    assert_eq(output_radial(t, 1, r, VRS).unwrap().factor, 2.0)
    let d = Dataset::new(
      [..ids, "T"],
      [..xs, [cap, 2.0, 2.0]],
      [..Array::make(n, [2.0]), [1.0]],
    ).unwrap()
    assert_eq(radial_refined(d, n, d, VRS, output=true).unwrap().factor, 1.0)
  }
}

///|
test "a relaxed unit copy cannot manufacture a second margin at the target" {
  // The last budget is implied by the second one at every reference
  // mixture. T has slack in the copy, but contributes no gap at all
  // when it is included in its own reference set.
  let b = 4.3000000000000007e-7
  let cap = 2.4000000000000003e-7
  for scale in [1.0, 2.0, 3.0, 0.5, 0.1, 0.2, 0.3] {
    for limit in [2.0, 2.5, 4.0] {
      let row = [cap, 2.0, limit * scale]
      let xs = [
        [5.0e-8, 3.0, 3.0 * scale],
        [b, 1.0, scale],
        [8.6e-7, 0.5, 0.5 * scale],
      ]
      let t = Dataset::new(["T"], [row], [[1.0]]).unwrap()
      let r = Dataset::new(["A", "B", "C"], xs, [[2.0], [2.0], [2.0]]).unwrap()
      let d = Dataset::new(["A", "B", "C", "T"], [..xs, row], [
        [2.0],
        [2.0],
        [2.0],
        [1.0],
      ]).unwrap()
      let gx = [0.0, 0.0, 0.0]
      assert_true(output_radial(t, 0, r, VRS) is Err(Infeasible))
      assert_true(additive(t, 0, r, VRS) is Err(Infeasible))
      assert_true(directional(t, 0, r, VRS, gx, [1.0]) is Err(Infeasible))
      assert_eq(radial_refined(d, 3, d, VRS, output=true).unwrap().factor, 1.0)
      assert_true(super_efficiency(d, 3, VRS, output=true) is Err(Infeasible))
      assert_eq(additive(d, 3, d, VRS).unwrap().normalized_gain, 0.0)
      assert_eq(directional(d, 3, d, VRS, gx, [1.0]).unwrap().distance, 0.0)
    }
  }
}

///|
test "an exact change of units preserves a product cut with a common odd divisor" {
  // 6, 15 and 24 ticks have a common factor of 3. The third input
  // is exactly 3/2 of the first at both endpoints and at the cut.
  // Input two requires at least half of B. The unchanged third budget
  // permits exactly that share, even when the first budget is looser.
  let a = [6.0e-6, 3.0, 9.0e-6]
  let b = [2.4e-5, 1.0, 3.6e-5]
  let t = 15.0 * 1.0e-6
  let cap = t * 1.5
  let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  let tight = [t, 2.0, cap]
  for allowance in [cap, 3.0e-5] {
    let loose = [allowance, 2.0, cap]
    let d = Dataset::new(["T", "U"], [tight, loose], [[1.0], [1.0]]).unwrap()
    let all = Dataset::new(["A", "B", "T", "U"], [a, b, tight, loose], [
      [2.0],
      [2.0],
      [1.0],
      [1.0],
    ]).unwrap()
    let single = Dataset::new(["U"], [loose], [[1.0]]).unwrap()
    for
      (data, i, reference) in [
        (d, 0, r),
        (d, 1, r),
        (all, 2, all),
        (all, 3, all),
        (single, 0, r),
      ] {
      let z = radial_refined(data, i, reference, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      assert_eq(
        directional(data, i, reference, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      near(
        additive(data, i, reference, VRS).unwrap().normalized_gain,
        2.0 - t / data.xs[i][0],
      )
    }
  }
  let below = (cap.reinterpret_as_int64() - 1L).reinterpret_as_double()
  let strict = Dataset::new(["S"], [[3.0e-5, 2.0, below]], [[1.0]]).unwrap()
  assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "a decimal inverse cannot displace an exact product demand by one ulp" {
  // Both endpoints and the original demand have exact binary ratio 5.
  // A shortest-decimal division maps the unchanged third demand to the
  // next Double above 87 ticks. Output two permits at most 20/167 of B.
  let a = [0.00067, 168.0, 0.00335]
  let b = [0.00234, 1.0, 0.0117]
  let tick = 87.0 * 1.0e-5
  let cap = 5.0 * tick
  let t = [tick, 148.0, cap]
  let u = [tick * 0.75, 148.0, cap]
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    a, b, t, u,
  ]).unwrap()
  let single = Dataset::new(["U"], [[2.0]], [u]).unwrap()
  for
    (data, i, reference) in [
      (d, 0, r),
      (d, 1, r),
      (all, 2, all),
      (all, 3, all),
      (single, 0, r),
    ] {
    let z = radial_refined(data, i, reference, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    near(z.weights[1], 20.0 / 167.0)
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      tick / data.ys[i][0] - 0.5,
    )
    assert_eq(
      directional(data, i, reference, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
  }
  let higher = (cap.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let strict = Dataset::new(["S"], [[2.0]], [[u[0], 148.0, higher]]).unwrap()
  assert_true(input_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "unrelated slack cannot hide a witnessed pair of converted prices" {
  // The fourth input costs one at both peers in the first case.
  // In the others it varies, but the same half mixture still fits.
  let tick = 13.0 * 1.0e-7
  let cap = tick * 5.0
  let t = [tick, 2.0, cap, 2.0]
  let u = [1.95e-6, 2.0, cap, 2.0]
  let v = [1.95e-6, 2.0, cap, 3.0]
  for (x, y) in [(1.0, 1.0), (1.0, 3.0), (1.5, 2.1), (3.0, 1.0)] {
    let a = [2.0e-7, 3.0, 1.0e-6, x]
    let b = [2.4e-6, 1.0, 1.2e-5, y]
    let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
    let d = Dataset::new(["T", "U", "V"], [t, u, v], [[1.0], [1.0], [1.0]]).unwrap()
    let all = Dataset::new(["A", "B", "T", "U", "V"], [a, b, t, u, v], [
      [2.0],
      [2.0],
      [1.0],
      [1.0],
      [1.0],
    ]).unwrap()
    for
      (data, i, reference) in [
        (d, 1, r),
        (d, 2, r),
        (all, 3, all),
        (all, 4, all),
      ] {
      let z = radial_refined(data, i, reference, VRS, output=true).unwrap()
      assert_eq(z.factor, 2.0)
      assert_eq(z.weights[0], 0.5)
      assert_eq(z.weights[1], 0.5)
      near(z.input_slacks[3], data.xs[i][3] - (x + y) / 2.0)
      assert_eq(
        directional(data, i, reference, VRS, [0.0, 0.0, 0.0, 0.0], [1.0]).unwrap().distance,
        1.0,
      )
      near(
        additive(data, i, reference, VRS).unwrap().normalized_gain,
        3.0 - tick / u[0] - (x + y) / 2.0 / data.xs[i][3],
      )
    }
    let blocked = Dataset::new(["T", "W"], [t, [u[0], 2.0, cap, 0.9]], [
      [1.0],
      [1.0],
    ]).unwrap()
    assert_true(output_radial(blocked, 1, r, VRS) is Err(Infeasible))
  }
}

///|
test "observed product survives a displaced decimal inverse" {
  // The third output limits B to 1/22. At that share the first output
  // is 48 ticks, observed together with its twelvefold product. Converting
  // those ticks back via shortest decimals overshoots that product.
  let tick = 48.0 * 1.0e-8
  let cap = tick * 12.0
  let a = [4.3e-7, 5.16e-6, 111.0]
  let b = [1.53e-6, 1.836e-5, 1.0]
  let t = [tick, cap, 106.0]
  let u = [tick * 0.75, cap, 106.0]
  let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    a, b, t, u,
  ]).unwrap()
  for
    (data, i, reference) in [(d, 0, r), (d, 1, r), (all, 2, all), (all, 3, all)] {
    let z = radial_refined(data, i, reference, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    near(z.weights[1], 1.0 / 22.0)
    assert_eq(
      directional(data, i, reference, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      tick / data.ys[i][0] - 0.5,
    )
  }
  let higher = (cap.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let strict = Dataset::new(["T", "S"], [[2.0], [2.0]], [
    t,
    [u[0], higher, 106.0],
  ]).unwrap()
  assert_true(input_radial(strict, 1, r, VRS) is Err(Infeasible))
}

///|
test "a wasteful copy of the target cannot create a second tradeoff" {
  // Inputs one and three pin B to 1/99. Only V exceeds U's second
  // allowance, and V saves nothing elsewhere. It cannot price the edge.
  let a = [42.0 * 0.0001, 2.0, 100.0, 0.00042]
  let b = [0.0141, 3.0, 1.0, 0.00141]
  let tick = 43.0 * 1.0e-5
  let u = [0.0043, 3.0, 99.0, tick * 2.0]
  let v = [0.0043, 4.0, 99.0, tick * 2.0]
  let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  let d = Dataset::new(["U", "V"], [u, v], [[1.0], [1.0]]).unwrap()
  let all = Dataset::new(["A", "B", "U", "V"], [a, b, u, v], [
    [2.0],
    [2.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for
    (data, i, reference) in [(d, 0, r), (d, 1, r), (all, 2, all), (all, 3, all)] {
    let z = radial_refined(data, i, reference, VRS, output=true).unwrap()
    assert_eq(z.factor, 2.0)
    near(z.weights[1], 1.0 / 99.0)
    near(z.input_slacks[1], data.xs[i][1] - 2.0 - 1.0 / 99.0)
    assert_eq(
      directional(data, i, reference, VRS, [0.0, 0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      2.5 - (2.0 + 1.0 / 99.0) / data.xs[i][1],
    )
  }
  let lower = (u[0].reinterpret_as_int64() - 1L).reinterpret_as_double()
  let strict = Dataset::new(["S", "V"], [[lower, 3.0, 99.0, u[3]], v], [
    [1.0],
    [1.0],
  ]).unwrap()
  assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "joint_face_audit a rounded quotient cannot move literal endpoints on relaxation" {
  // The second input needs at least 6/11 of B. That mix costs .017
  // and .051 on the other axes. The third limit rounds UP from .051;
  // relaxing the first input cannot raise the price of the mix.
  let a = [0.011, 12.0, 0.033]
  let b = [0.022, 1.0, 0.066]
  let cap = 0.017 * 3.0
  let t = [0.017, 6.0, cap]
  let u = [0.018, 6.0, cap]
  let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  let d = Dataset::new(["T", "U"], [t, u], [[1.0], [1.0]]).unwrap()
  let single = Dataset::new(["U"], [u], [[1.0]]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [a, b, t, u], [
    [2.0],
    [2.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for
    (data, i, reference) in [
      (d, 0, r),
      (d, 1, r),
      (single, 0, r),
      (all, 2, all),
      (all, 3, all),
    ] {
    assert_eq(output_radial(data, i, reference, VRS).unwrap().factor, 2.0)
    let z = radial_refined(data, i, reference, VRS, output=true).unwrap()
    assert_eq(z.factor, 2.0)
    near(z.weights[1], 6.0 / 11.0)
    near(z.input_slacks[0], data.xs[i][0] - 0.017)
    assert_eq(
      directional(data, i, reference, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      2.0 - 0.017 / data.xs[i][0],
    )
  }
  let lower = (0.051.reinterpret_as_int64() - 1L).reinterpret_as_double()
  let strict = Dataset::new(["S"], [[0.018, 6.0, lower]], [[1.0]]).unwrap()
  assert_true(output_radial(strict, 0, r, VRS) is Err(Infeasible))
}

///|
test "joint_face_audit a spurious multiplier cannot cover or create a shortfall" {
  // The two quotients look like 3 + one ulp and 12 - one ulp.
  // Neither is a new unit. In the first case B <= 6/11, so even a
  // demand just above .051 is excessive. In the second B <= 44/50
  // gives .001128, above the requested output.
  for
    (a, b, t, u, ok) in [
      (
        [0.011, 12.0, 0.033],
        [0.022, 1.0, 0.066],
        [0.017, 6.0, 0.017 * 3.0],
        [0.016, 6.0, 0.017 * 3.0],
        false,
      ),
      (
        [5.0e-5, 51.0, 0.0006],
        [0.0001, 1.0, 0.0012],
        [9.4e-5, 7.0, 9.4e-5 * 12.0],
        [9.3e-5, 7.0, 9.4e-5 * 12.0],
        true,
      ),
    ] {
    let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
    let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
    let all = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
      a, b, t, u,
    ]).unwrap()
    for i in [0, 1] {
      let z = radial_refined(d, i, r, VRS)
      if ok {
        assert_eq(z.unwrap().factor, 0.5)
        near(z.unwrap().weights[1], 44.0 / 50.0)
      } else {
        assert_true(z is Err(Infeasible))
      }
      assert_eq(
        input_radial(all, i + 2, all, VRS).unwrap().factor,
        if ok {
          0.5
        } else {
          1.0
        },
      )
    }
  }
}

///|
test "joint_face_audit observed proportional literals survive a looser copy" {
  // 4.6 and its exact binary multiple lie on the same ray as both
  // endpoints. The original price pair is observed, not synthesized
  // from a rounded inverse of the looser first allowance.
  let cap = 4.6 * 1.5
  let a = [4.0, 41.0, 6.0]
  let b = [8.0, 1.0, 12.0]
  let t = [4.6, 35.0, cap]
  let u = [4.7, 35.0, cap]
  let r = Dataset::new(["A", "B"], [a, b], [[2.0], [2.0]]).unwrap()
  let d = Dataset::new(["T", "U"], [t, u], [[1.0], [1.0]]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [a, b, t, u], [
    [2.0],
    [2.0],
    [1.0],
    [1.0],
  ]).unwrap()
  for
    (data, i, reference) in [(d, 0, r), (d, 1, r), (all, 2, all), (all, 3, all)] {
    let z = radial_refined(data, i, reference, VRS, output=true).unwrap()
    assert_eq(z.factor, 2.0)
    near(z.weights[1], 0.15)
    assert_eq(
      directional(data, i, reference, VRS, [0.0, 0.0, 0.0], [1.0]).unwrap().distance,
      1.0,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      2.0 - 4.6 / data.xs[i][0],
    )
  }
  let lower = (cap.reinterpret_as_int64() - 1L).reinterpret_as_double()
  let strict = Dataset::new(["T", "S"], [t, [4.7, 35.0, lower]], [[1.0], [1.0]]).unwrap()
  assert_true(output_radial(strict, 1, r, VRS) is Err(Infeasible))
}

///|
test "joint_face_audit an observed decimal product wins the same tie after relaxation" {
  // 5/50 of B yields .00055. Both peers and T reproduce the second
  // spelling by multiplication by ten, in both directions. U relaxes
  // the original demand but leaves that product unchanged.
  let a = [0.0005, 51.0, 0.005]
  let b = [0.001, 1.0, 0.01]
  let cap = 0.00055 * 10.0
  let t = [0.00055, 46.0, cap]
  let u = [0.00054, 46.0, cap]
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    a, b, t, u,
  ]).unwrap()
  for
    (data, i, reference) in [(d, 0, r), (d, 1, r), (all, 2, all), (all, 3, all)] {
    let z = radial_refined(data, i, reference, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    near(z.weights[1], 0.1)
    assert_eq(
      directional(data, i, reference, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      0.00055 / data.ys[i][0] - 0.5,
    )
  }
  let higher = (cap.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let strict = Dataset::new(["T", "S"], [[2.0], [2.0]], [
    t,
    [u[0], 46.0, higher],
  ]).unwrap()
  assert_true(input_radial(strict, 1, r, VRS) is Err(Infeasible))
}

///|
test "a rounded endpoint keeps the observed conversion when the other demand falls" {
  // A's tenfold output rounds below .006. Its price, B's price and
  // the binding demand all round-trip through the source column.
  // The midpoint established by T must still be available to U.
  let a = [0.0006, 3.0, 0.0006 * 10.0]
  let b = [0.001, 1.0, 0.01]
  let t = [0.0008, 2.0, 0.008]
  let u = [0.0007, 2.0, 0.008]
  let d = Dataset::new(["T", "U"], [[2.0], [2.0]], [t, u]).unwrap()
  let r = Dataset::new(["A", "B"], [[1.0], [1.0]], [a, b]).unwrap()
  let all = Dataset::new(["A", "B", "T", "U"], [[1.0], [1.0], [2.0], [2.0]], [
    a, b, t, u,
  ]).unwrap()
  for
    (data, i, reference) in [(d, 0, r), (d, 1, r), (all, 2, all), (all, 3, all)] {
    assert_eq(input_radial(data, i, reference, VRS).unwrap().factor, 0.5)
    let z = radial_refined(data, i, reference, VRS).unwrap()
    assert_eq(z.factor, 0.5)
    near(z.weights[1], 0.5)
    near(z.output_slacks[0], 0.0008 - data.ys[i][0])
    assert_eq(
      directional(data, i, reference, VRS, [1.0], [0.0, 0.0, 0.0]).unwrap().distance,
      0.5,
    )
    near(
      additive(data, i, reference, VRS).unwrap().normalized_gain,
      0.0008 / data.ys[i][0] - 0.5,
    )
  }
  let higher = (u[2].reinterpret_as_int64() + 1L).reinterpret_as_double()
  let strict = Dataset::new(["T", "S"], [[2.0], [2.0]], [t, [u[0], 2.0, higher]]).unwrap()
  assert_true(input_radial(strict, 1, r, VRS) is Err(Infeasible))
}
