///|
/// Lexicographic second stage: hold the radial optimum and maximize normalized slacks.
/// The budget covers both stages; peer decompositions need not be unique.
pub fn radial_refined(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  output~ : Bool = false,
  budget~ : Int32 = 10000,
) -> Result[RadialResult, DeaError] {
  solve_radial(data, unit, reference, returns, output, true, budget)
}

///|
/// Strong efficiency requires a unit radial factor AND no material normalized slack.
pub fn strongly_efficient(
  data : Dataset,
  unit : Int32,
  result : RadialResult,
  tolerance~ : Double = 1.0e-6,
) -> Result[Bool, DeaError] {
  if unit < 0 ||
    unit >= data.size() ||
    !finite(tolerance) ||
    tolerance <= 0.0 ||
    tolerance > 0.01 {
    return Err(Invalid("invalid diagnostic index or tolerance"))
  }
  guard result.refinement is Some(proof) else {
    return Err(Invalid("strong efficiency requires a refined radial result"))
  }
  if !physical_equal(proof.source, data.labels) ||
    proof.row != unit ||
    proof.factor != result.factor ||
    proof.sx != result.input_slacks ||
    proof.sy != result.output_slacks {
    return Err(Invalid("refinement belongs to another panel or was changed"))
  }
  if result.unit != data.labels[unit] ||
    result.input_slacks.length() != data.input_count() ||
    result.output_slacks.length() != data.output_count() {
    return Err(Invalid("result does not match unit dimensions"))
  }
  // Public result arrays are mutable; NaN comparisons must not certify efficiency.
  if !finite(result.factor) ||
    result.factor <= 0.0 ||
    result.input_slacks.any(fn(v) { !finite(v) }) ||
    result.output_slacks.any(fn(v) { !finite(v) }) {
    return Err(Invalid("diagnostic requires finite factor and slacks"))
  }
  if (result.factor - 1.0).abs() > tolerance {
    return Ok(false)
  }
  for j in 0..<data.input_count() {
    if result.input_slacks[j].abs() / data.xs[unit][j] > tolerance {
      return Ok(false)
    }
  }
  for j in 0..<data.output_count() {
    if result.output_slacks[j].abs() / data.ys[unit][j] > tolerance {
      return Ok(false)
    }
  }
  Ok(true)
}
