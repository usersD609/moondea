///|
test "output-only direction matches radial expansion at large scales" {
  let data = Dataset::new(["A", "B"], [[0.3], [30000.0]], [[30000.0], [0.3]]).unwrap()
  let phi = output_radial(data, 1, data, CRS).unwrap().factor
  for gy in [1.0, 0.5, 0.125] {
    let result = directional(data, 1, data, CRS, [0.0], [gy]).unwrap()
    assert_true(((result.distance * gy + 1.0) / phi - 1.0).abs() < 1.0e-12)
    assert_true((result.projected_outputs[0] / 3.0e9 - 1.0).abs() < 1.0e-12)
    assert_true(result.residual <= 1.0e-6)
  }
}

///|
test "direction fractions link input output and simultaneous distances" {
  let d = Dataset::new(["poor", "good"], [[2.0], [1.0]], [[1.0], [2.0]]).unwrap()
  near(directional(d, 0, d, VRS, [1.0], [0.0]).unwrap().distance, 0.5)
  near(directional(d, 0, d, VRS, [0.0], [1.0]).unwrap().distance, 1.0)
  near(directional(d, 0, d, VRS, [1.0], [1.0]).unwrap().distance, 0.5)
  assert_true(directional(d, 0, d, VRS, [0.0], [0.0]) is Err(_))
  assert_true(directional(d, 0, d, VRS, [2.0], [0.0]) is Err(_))
  assert_true(directional(d, 0, d, VRS, [], [1.0]) is Err(_))
}

///|
test "scaled directions include the decimal threshold on both axes" {
  let d = Dataset::new(["A", "B"], [[1.0], [3.0]], [[1.0], [3.0]]).unwrap()
  let result = directional(d, 0, d, CRS, [3.0e-8], [3.0e-8]).unwrap()
  near(result.distance, 0.0)
  for v in [2.999999e-8, 1.0e-8] {
    assert_true(directional(d, 0, d, CRS, [v], [1.0]) is Err(Invalid(_)))
    assert_true(directional(d, 0, d, CRS, [1.0], [v]) is Err(Invalid(_)))
  }
  let below = (1.0e-8.reinterpret_as_int64() - 1L).reinterpret_as_double()
  assert_true(directional(d, 1, d, CRS, [below], [1.0]) is Err(Invalid(_)))
}
