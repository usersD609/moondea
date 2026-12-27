///|
pub struct DirectionalResult {
  unit : String
  distance : Double
  weights : Array[Double]
  projected_inputs : Array[Double]
  projected_outputs : Array[Double]
  residual : Double
  iterations : Int32
}

///|
// A positive component alone must reach the exact binary64 threshold.
// The scaled comparison also includes rounding of the relative measurement
// and the product (e.g. 3e-8 * (1/3)). Do not relax LP feasibility checks.
fn direction_in_range(component : Double, relative : Double) -> Bool {
  component == 0.0 ||
  (
    component >= 1.0e-8 &&
    component * relative >=
    (1.0e-8.reinterpret_as_int64() - 3L).reinterpret_as_double()
  )
}

///|
// Reject invalid requests before any joint-face pivot can spend the budget.
fn validate_direction(
  gx : Array[Double],
  gy : Array[Double],
  relative_x0 : Array[Double],
  relative_y0 : Array[Double],
) -> Result[Unit, DeaError] {
  if gx.length() != relative_x0.length() || gy.length() != relative_y0.length() {
    return Err(Invalid("direction dimension mismatch"))
  }
  let mut nonzero = false
  for row in [gx, gy] {
    for v in row {
      if !finite(v) || v < 0.0 || v > 1.0 {
        return Err(Invalid("direction fractions must lie in [0,1]"))
      }
      if v > 0.0 {
        nonzero = true
      }
    }
  }
  if !nonzero {
    return Err(Invalid("zero direction"))
  }
  // Scaled direction coefficients must remain above simplex pivot resolution.
  for j in 0..<gx.length() {
    if !direction_in_range(gx[j], relative_x0[j]) {
      return Err(
        Invalid("scaled input direction is below numerical resolution"),
      )
    }
  }
  for j in 0..<gy.length() {
    if !direction_in_range(gy[j], relative_y0[j]) {
      return Err(
        Invalid("scaled output direction is below numerical resolution"),
      )
    }
  }
  Ok(())
}

///|
/// Direction components are fractions of the evaluation row, each in [0,1].
/// beta contracts x by beta*gx*x0 and expands y by beta*gy*y0.
pub fn directional(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  gx : Array[Double],
  gy : Array[Double],
  budget~ : Int32 = 10000,
) -> Result[DirectionalResult, DeaError] {
  let p = match scale_panel(data, unit, reference, budget, direction=(gx, gy)) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let n = p.indices.length()
  let a = []
  let b = []
  for j in 0..<gx.length() {
    let row = p.x.map(fn(x) { x[j] })
    row.push(precise(gx[j]).mul(p.x0[j]))
    a.push(row)
    b.push(p.x0[j])
  }
  for j in 0..<gy.length() {
    let row = p.y.map(fn(y) { y[j].neg() })
    row.push(precise(gy[j]).mul(p.y0[j]))
    a.push(row)
    b.push(p.y0[j].neg())
  }
  returns_constraints(a, b, n + 1, n, returns)
  let c = Array::make(n + 1, 0.0)
  c[n] = 1.0
  let sol = match
    solve_model(
      a,
      b,
      c,
      budget - p.presolve,
      mixtures=p.mixtures,
      alternatives=p.alternatives,
      limits=p.reading_limits(),
      blocked=p.blocked,
    ) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let weights = p.peer_weights(sol.values, reference.size())
  let beta = sol.values[n]
  let px = Array::make(gx.length(), 0.0)
  let py = Array::make(gy.length(), 0.0)
  for i in 0..<reference.size() {
    for j in 0..<gx.length() {
      px[j] = px[j] + weights[i] * reference.xs[i][j]
    }
    for j in 0..<gy.length() {
      py[j] = py[j] + weights[i] * reference.ys[i][j]
    }
  }
  let mut residual = 0.0
  for j in 0..<gx.length() {
    residual = residual.max(
      (px[j] / data.xs[unit][j] - (1.0 - beta * gx[j])).max(0.0),
    )
  }
  for j in 0..<gy.length() {
    let target = (1.0 + beta * gy[j]) * data.ys[unit][j]
    if !finite(target) || target <= 0.0 || !finite(py[j]) {
      return Err(Numerical("invalid directional output projection"))
    }
    residual = residual.max((target - py[j]).max(0.0) / target)
  }
  if !finite(beta) || !finite(residual) || residual > 1.0e-6 {
    return Err(Numerical("directional residual validation failed"))
  }
  Ok({
    unit: data.labels[unit],
    distance: beta,
    weights,
    projected_inputs: px,
    projected_outputs: py,
    residual,
    iterations: sol.iterations + p.presolve,
  })
}
