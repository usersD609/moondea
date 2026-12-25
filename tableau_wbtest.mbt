///|
// Small binary64 tableaux for testing the generic solver independent of DEA.
fn solve_linear(
  a : Array[Array[Double]],
  b : Array[Double],
  c : Array[Double],
  budget : Int32,
  slack_weights~ : Array[Precise] = [],
) -> Result[LinearSolution, DeaError] {
  solve_model(
    a.map(fn(row) { row.map(precise) }),
    b.map(precise),
    c,
    budget,
    slack_weights~,
  )
}

///|
fn near(a : Double, b : Double) -> Unit raise {
  assert_true((a - b).abs() < 1.0e-6 * (1.0 + b.abs()))
}

///|
test "secondary improvement respects the primary optimum and shared pivot budget" {
  let rows = [[1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
  let bounds = [1.0, 1.0, 0.0]
  let primary = [1.0, 0.0]
  let slack_weights = [2.0, 1.0, 2.0].map(precise)
  assert_true(
    solve_linear(rows, bounds, primary, 1, slack_weights~)
    is Err(IterationLimit),
  )
  let optimum = solve_linear(rows, bounds, primary, 2, slack_weights~).unwrap()
  assert_eq(optimum.objective, 1.0)
  assert_eq(optimum.values[1], 1.0)
  assert_eq(optimum.iterations, 2)
}

///|
test "two phase optimization and original feasibility" {
  let s = solve_linear([[6.0, 4.0], [1.0, 2.0]], [24.0, 6.0], [5.0, 4.0], 1000).unwrap()
  near(s.objective, 21.0)
  near(s.values[0], 3.0)
  near(s.values[1], 1.5)
  let equality = solve_linear([[1.0], [-1.0]], [2.0, -2.0], [1.0], 1000).unwrap()
  near(equality.values[0], 2.0)
  assert_true(s.iterations > 0)
}

///|
test "infeasible unbounded and budget are separate outcomes" {
  assert_true(
    solve_linear([[1.0], [-1.0]], [1.0, -2.0], [1.0], 1000) is Err(Infeasible),
  )
  assert_true(solve_linear([[-1.0]], [-1.0], [1.0], 1000) is Err(Unbounded))
  assert_true(solve_linear([[1.0]], [1.0], [1.0], 0) is Err(IterationLimit))
  assert_true(
    solve_linear([[0.0], [0.0], [1.0]], [0.0, 0.0, 3.0], [1.0], 1000) is Ok(_),
  )
}
