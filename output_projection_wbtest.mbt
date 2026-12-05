///|
test "large output expansion uses radial target scale for residuals" {
  let v = 7.1
  let ratio = 100000.0
  let d = Dataset::new(["A", "B"], [[v], [v * ratio]], [[v * ratio], [v]]).unwrap()
  for refined in [false, true] {
    let r = (if refined {
      radial_refined(d, 1, d, CRS, output=true)
    } else {
      output_radial(d, 1, d, CRS)
    }).unwrap()
    assert_true((r.factor / (ratio * ratio) - 1.0).abs() < 1.0e-9)
    assert_true((r.weights[0] / ratio - 1.0).abs() < 1.0e-9)
    assert_true(
      (r.projected_outputs[0] / (v * ratio * ratio) - 1.0).abs() < 1.0e-9,
    )
    assert_true(r.residual < 1.0e-9)
  }
}

///|
test "projection rejects invalid arithmetic and real target violations" {
  let d = Dataset::new(["A", "B"], [[1.0], [2.0]], [[1.0], [1.0]]).unwrap()
  assert_true(
    projection(d, 1, d, [1.9, 0.0], 2.0, 0, output=true) is Err(Numerical(_)),
  )
  assert_true(
    projection(d, 1, d, [2.0, 0.0], 0.0, 0, output=true) is Err(Numerical(_)),
  )
  assert_true(
    projection(d, 1, d, [1.0e308, 0.0], 1.0e308, 0, output=true)
    is Err(Numerical(_)),
  )
}

///|
test "simplex ratio test preserves a tiny feasible optimum" {
  let s = solve_linear(
    [[1000000.0], [1000000.0]],
    [0.00001, 0.000001],
    [1.0],
    1000,
  ).unwrap()
  assert_true((s.values[0] / 1.0e-12 - 1.0).abs() < 1.0e-10)
}

///|
test "rational cancellation survives near parallel constraints" {
  let one = precise(1.0)
  let small = precise(1.0e-30)
  assert_true(one.add(small).sub(one).compare(small) == 0)
  let third = one.div(precise(3.0))
  assert_true(third.mul(precise(3.0)).compare(one) == 0)
  for x in [0.0, -0.0, 0.1, -7.1, 1.0e-300, 1.0e300] {
    assert_true(precise(x).value() == x)
  }
}

///|
test "output benchmark includes targets scores and ranks after large expansion" {
  let table = read_csv("unit,input:x,output:y\nA,7.1,710000\nB,710000,7.1").unwrap()
  let request = Json::object({
    "schema": Json(1),
    "operation": Json("benchmark"),
    "data": table.to_json(),
    "orientation": Json("output"),
  })
  match execute_request(request.stringify()).unwrap() {
    Object(result) => {
      match result["summary"] {
        Object(summary) => {
          assert_eq(summary["failures"], Json(0))
          match summary["rows"] {
            Array(scores) => {
              assert_eq(scores.length(), 2)
              for i in 0..<2 {
                match scores[i] {
                  Object(score) => {
                    assert_eq(
                      score["unit"],
                      if i == 0 {
                        Json("A")
                      } else {
                        Json("B")
                      },
                    )
                    assert_eq(score["rank"], Json(i + 1))
                    match score["score"] {
                      Number(v, ..) =>
                        assert_true(
                          (v / (if i == 0 { 1.0 } else { 1.0e-10 }) - 1.0).abs() <
                          1.0e-9,
                        )
                      _ => fail("expected numeric score")
                    }
                  }
                  _ => fail("expected score row")
                }
              }
            }
            _ => fail("expected rankings")
          }
        }
        _ => fail("expected summary")
      }
      match result["results"] {
        Array(rows) => {
          assert_eq(rows.length(), 2)
          for row in rows {
            match row {
              Object(r) => assert_eq(r["status"], Json("ok"))
              _ => fail("expected result row")
            }
          }
        }
        _ => fail("expected results")
      }
    }
    _ => fail("expected benchmark")
  }
}

///|
test "near duplicate output rows preserve NDRS optimum" {
  let x = [
    [0.003876546423742676],
    [848.171243128987],
    [289.9876725856657],
    [330.8774568935683],
  ]
  let y = [
    [0.06484668094317574, 0.0648466809330701],
    [0.09681509341647761, 0.09681509338372297],
    [0.06959814325458052, 0.06959814323259186],
    [34.51320591025679, 34.513205879138575],
  ]
  let d = Dataset::new(["A", "B", "C", "D"], x, y).unwrap()
  // A has strictly greatest output/input productivity in both dimensions.
  let weight = x[2][0] / x[0][0]
  let expected = weight * (y[0][0] / y[2][0]).min(y[0][1] / y[2][1])
  for refined in [false, true] {
    let r = (if refined {
      radial_refined(d, 2, d, NDRS, output=true)
    } else {
      output_radial(d, 2, d, NDRS)
    }).unwrap()
    assert_true((r.factor / expected - 1.0).abs() < 1.0e-9)
    assert_true((r.weights[0] / weight - 1.0).abs() < 1.0e-8)
    assert_true(r.residual < 1.0e-9)
  }
}

///|
test "refinement retains rounded radial face with two binding outputs" {
  let x = [
    [0.3859874956675056],
    [20.925560761407823],
    [0.015445453288114462],
    [0.2385522101066134],
    [0.004290922812132551],
  ]
  let y = [
    [0.0030396980264512, 0.004912996650377719],
    [13.552303439563703, 0.010556054590415266],
    [402.12029904103343, 19.8491854308024],
    [0.0050684503968474095, 0.00941037025514844],
    [4.453383195008971, 119.08052252212799],
  ]
  let d = Dataset::new(["A", "B", "C", "D", "E"], x, y).unwrap()
  // C and E dominate every other ray; intersect their two output constraints
  // and the input bound directly, independently of the simplex implementation.
  let a = y[2][0] / y[3][0] - y[2][1] / y[3][1]
  let b = y[4][0] / y[3][0] - y[4][1] / y[3][1]
  let wc = x[3][0] / (x[2][0] - x[4][0] * a / b)
  let we = -a / b * wc
  let expected = (wc * y[2][0] + we * y[4][0]) / y[3][0]
  let raw = output_radial(d, 3, d, CRS).unwrap()
  let refined = radial_refined(d, 3, d, CRS, output=true).unwrap()
  assert_eq(refined.factor, raw.factor)
  assert_true((refined.factor / expected - 1.0).abs() < 1.0e-9)
  assert_true((refined.weights[2] / wc - 1.0).abs() < 1.0e-8)
  assert_true((refined.weights[4] / we - 1.0).abs() < 1.0e-8)
  assert_true(refined.residual < 1.0e-9)
}
