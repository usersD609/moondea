///|
test "normalization must not reverse an exact one-unit cross-product difference" {
  // C's third input fixes the minimum VRS radial factor at 1. The normalized
  // input cost of A is strictly greater than B's by 1 / (858737279*751136899).
  assert_eq(424291485L * 751136899L - 371127466L * 858737279L, 1L)
  let d = Dataset::new(
    ["A", "B", "C"],
    [
      [424292485.0, 1000.0, 1.0],
      [1000.0, 371128466.0, 1.0],
      [858737279.0, 751136899.0, 1.0],
    ],
    [[1.0], [1.0], [1.0]],
  ).unwrap()
  for peers in [d, d.select([1, 0]).unwrap()] {
    let r = radial_refined(d, 2, peers, VRS).unwrap()
    let a = additive(d, 2, peers, VRS).unwrap()
    assert_eq(r.factor, 1.0)
    assert_eq(r.projected_inputs, [1000.0, 371128466.0, 1.0])
    assert_eq(a.target.projected_inputs, r.projected_inputs)
  }
}

///|
test "extreme cancelling exponents cannot change schema, index, budget or observations" {
  // This denotes ten, not one. Clipping the exponent before subtracting
  // fractional digits would silently select B instead of rejecting the row.
  let ten = "0." + Array::make(99999, "0").join("") + "1e100001"
  let panel = fn(x : String, version : String) {
    "{\"schema\":\{version},\"names\":[\"A\",\"B\"],\"inputs\":[[\{x}],[2]],\"outputs\":[[1],[1]],\"input_names\":[\"x\"],\"output_names\":[\"y\"]}"
  }
  let data = panel("1", "1")
  let request = fn(schema : String, unit : String, budget : String) {
    execute_request(
      "{\"schema\":\{schema},\"operation\":\"radial\",\"data\":\{data},\"unit\":\{unit},\"budget\":\{budget}}",
    )
  }
  assert_true(request("1", "1", "10") is Ok(_))
  assert_true(request("1", ten, "10") is Err(Invalid(_)))
  assert_true(request(ten, "1", "10") is Err(Invalid(_)))
  assert_true(request("1", "1", ten) is Err(Invalid(_)))
  assert_true(read_json(panel("1", ten)) is Err(Invalid(_)))
  let changed = panel(ten, "1")
  assert_true(read_json(changed) is Err(Invalid(_)))
  for field in ["reference", "after"] {
    let op = if field == "after" { "productivity" } else { "radial" }
    let text = "{\"schema\":1,\"operation\":\"\{op}\",\"unit\":1,\"data\":\{data},\"\{field}\":\{changed}}"
    assert_true(execute_request(text) is Err(Invalid(_)))
  }
  let full = "1." + Array::make(8190, "0").join("")
  assert_true(request(full, "10e-1", "1e1") is Ok(_))
  assert_true(request(full + "0", "1", "10") is Err(Invalid(_)))
}

///|
test "decimal CSV and snapshot preserve a collinear VRS improvement and external feasibility" {
  for
    rows in [
      "A,2,0.2,1\nB,1,0.1,2\nC,3,0.3,2", "A,2,2e-9,1\nB,1,1e-9,2\nC,3,3e-9,2", "A,2,0.58,1\nB,1,0.29,2\nC,3,0.87,2",
    ] {
    let table = read_csv("unit,input:x,output:p,output:q\n" + rows).unwrap()
    for t in [table, read_json(table.to_json().stringify()).unwrap()] {
      let d = t.dataset()
      let r = radial_refined(d, 0, d, VRS).unwrap()
      assert_eq(r.weights, [0.0, 0.5, 0.5])
      near(r.output_slacks[1], 1.0)
      assert_true(!strongly_efficient(d, 0, r).unwrap())
      near(additive(d, 0, d, VRS).unwrap().normalized_gain, 1.0)
      let peers = d.select([2, 1]).unwrap()
      near(additive(d, 0, peers, VRS).unwrap().normalized_gain, 1.0)
      near(
        directional(d, 0, peers, VRS, [0.0], [0.0, 1.0]).unwrap().distance,
        1.0,
      )
    }
  }
}

///|
test "distinct adjacent measurements must not be rounded onto an improving face" {
  let next = (0.3.reinterpret_as_int64() + 1L).reinterpret_as_double()
  let d = Dataset::new(["A", "B"], [[0.3], [next]], [[1.0], [2.0]]).unwrap()
  assert_eq(radial_refined(d, 0, d, VRS).unwrap().weights, [1.0, 0.0])
  assert_true(additive(d, 0, d.select([1]).unwrap(), VRS) is Err(Infeasible))
}

///|
test "a whole column multiplied by a decimal unit survives a JSON round trip" {
  for f in [0.1, 0.01, 1.0e-6] {
    let d = Dataset::new(
      ["A", "B", "C"],
      [[f, 3.0], [3.0 * f, 1.0], [2.0 * f, 2.0]],
      [[2.0], [2.0], [1.0]],
    ).unwrap()
    let text = PanelTable::new(d, ["x", "z"], ["y"])
      .unwrap()
      .to_json()
      .stringify()
    let restored = read_json(text).unwrap().dataset()
    let results = evaluate(restored, restored, VRS, output=true)
    assert_eq(results[2].unwrap().factor, 2.0)
    let summary = summarize(results, output=true).unwrap()
    assert_eq(summary.rows[2].rank, 3)
    near(summary.rows[2].score, 0.5)
  }
}

///|
test "rational optima round once to nearest binary64 including halfway and carry" {
  let one = precise(1.0)
  let half = one.div(precise(9007199254740992.0))
  let ratio = precise(5.0).div(precise(3.0))
  assert_eq(ratio.value(), 5.0 / 3.0)
  assert_eq(ratio.neg().value(), -5.0 / 3.0)
  assert_eq(one.add(half).value(), 1.0)
  assert_eq(one.add(half.mul(precise(3.0))).value(), 1.0000000000000004)
  assert_eq(precise(2.0).sub(half).value(), 2.0)
  let tiny = precise(1L.reinterpret_as_double())
  assert_eq(one.add(half).add(tiny).value(), 1.0000000000000002)
  assert_eq(one.add(half).sub(tiny).value(), 1.0)
  assert_eq(tiny.div(precise(2.0)).value(), 0.0)
  assert_eq(tiny.mul(precise(1.5)).value().reinterpret_as_int64(), 2L)
  let largest = precise(0x7fefffffffffffffL.reinterpret_as_double())
  assert_eq(largest.value().reinterpret_as_int64(), 0x7fefffffffffffffL)
  assert_true(largest.mul(precise(2.0)).value().is_inf())
}

///|
test "public factors and intensities expose correctly rounded ratios" {
  let row = Dataset::new(["T"], [[3.0]], [[5.0]]).unwrap()
  let peer = Dataset::new(["P"], [[5.0]], [[3.0]]).unwrap()
  assert_eq(input_radial(row, 0, peer, CRS).unwrap().weights, [5.0 / 3.0])
  assert_eq(output_radial(peer, 0, row, CRS).unwrap().weights, [5.0 / 3.0])
  let same = Dataset::new(["S"], [[5.0]], [[5.0]]).unwrap()
  assert_eq(radial_refined(row, 0, same, VRS).unwrap().factor, 5.0 / 3.0)
}
