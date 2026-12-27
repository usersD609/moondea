///|
pub struct AdditiveResult {
  unit : String
  normalized_gain : Double
  target : RadialResult
}

///|
/// Maximize sum(input slack / x0) + sum(output slack / y0), with no radial scaling.
pub fn additive(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  budget~ : Int32 = 10000,
) -> Result[AdditiveResult, DeaError] {
  let p = match scale_panel(data, unit, reference, budget) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let n = p.indices.length()
  let a = []
  let b = []
  for j in 0..<data.input_count() {
    a.push(p.x.map(fn(x) { x[j] }))
    b.push(p.x0[j])
  }
  for j in 0..<data.output_count() {
    a.push(p.y.map(fn(y) { y[j].neg() }))
    b.push(p.y0[j].neg())
  }
  returns_constraints(a, b, n, n, returns)
  // A combined Double cost per peer can erase a small improvement when
  // output gains are large. Optimize the actual row slacks instead. A zero
  // primary objective makes the entire feasible set available to this phase.
  let slack_weights = p.x0.map(slack_weight)
  for y in p.y0 {
    slack_weights.push(slack_weight(y))
  }
  let sol = match
    solve_model(
      a,
      b,
      Array::make(n, 0.0),
      budget - p.presolve,
      slack_weights~,
      mixtures=p.mixtures,
      alternatives=p.alternatives,
      limits=p.reading_limits(),
      blocked=p.blocked,
    ) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let target = match
    projection(
      data,
      unit,
      reference,
      p.peer_weights(sol.values, reference.size()),
      1.0,
      sol.iterations + p.presolve,
    ) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let mut gain = 0.0
  for j in 0..<data.input_count() {
    gain = gain + target.input_slacks[j] / data.xs[unit][j]
  }
  for j in 0..<data.output_count() {
    gain = gain + target.output_slacks[j] / data.ys[unit][j]
  }
  let expected = sol.slack_objective
  if !finite(gain) || (gain - expected).abs() > 1.0e-6 * (1.0 + gain.abs()) {
    return Err(Numerical("additive objective mismatch"))
  }
  // Keep the projection as an independent check, not the reported optimum:
  // cancellation after rounding the peer weights can create or erase a gain.
  Ok({ unit: data.labels[unit], normalized_gain: expected, target, })
}
