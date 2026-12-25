///|
priv struct Refinement {
  source : Array[String]
  row : Int32
  factor : Double
  sx : Array[Double]
  sy : Array[Double]
}

///|
pub struct RadialResult {
  priv refinement : Refinement?
  unit : String
  factor : Double
  weights : Array[Double]
  reference_names : Array[String]
  projected_inputs : Array[Double]
  projected_outputs : Array[Double]
  input_slacks : Array[Double]
  output_slacks : Array[Double]
  residual : Double
  iterations : Int32
}

///|
fn compatible(data : Dataset, reference : Dataset) -> Result[Unit, DeaError] {
  if data.input_count() != reference.input_count() ||
    data.output_count() != reference.output_count() {
    Err(Invalid("evaluation/reference dimensions differ"))
  } else {
    Ok(())
  }
}

///|
priv struct ScaledPanel {
  indices : Array[Int32]
  x : Array[Array[Precise]]
  y : Array[Array[Precise]]
  x0 : Array[Precise]
  y0 : Array[Precise]
  relative_x0 : Array[Double]
  relative_y0 : Array[Double]
}

///|
fn binary_scale(maximum : Double) -> Double {
  (maximum.reinterpret_as_int64() & 0x7ff0000000000000L).reinterpret_as_double()
}

///|
// Dominated columns are redundant by free disposal. Transfer their whole
// intensity to the dominating peer: inputs never grow, outputs never shrink,
// and the intensity sum (hence every returns constraint) is unchanged.
// Check the original range before presolve and retain ties and tradeoffs.
fn undominated(
  xs : Array[Array[Double]],
  ys : Array[Array[Double]],
) -> Array[Int32] {
  let indices = []
  for i in 0..<xs.length() {
    let dominated = for k in 0..<xs.length() {
      if i == k {
        continue
      }
      let mut strict = false
      let mut worse = false
      for j, v in xs[i] {
        if xs[k][j] > v {
          worse = true
          break
        }
        if xs[k][j] < v {
          strict = true
        }
      }
      if worse {
        continue
      }
      for j, v in ys[i] {
        if ys[k][j] < v {
          worse = true
          break
        }
        if ys[k][j] > v {
          strict = true
        }
      }
      if strict && !worse {
        break true
      }
    } nobreak {
      false
    }
    if !dominated {
      indices.push(i)
    }
  }
  indices
}

///|
// Dominated rows cannot overrule the convention of a panel's frontier.
fn measurement_steps(
  xs : Array[Array[Double]],
  ys : Array[Array[Double]],
) -> (Array[Double?], Array[Double?]) {
  let active = undominated(xs, ys)
  (
    panel_steps(active.map(fn(i) { xs[i] })),
    panel_steps(active.map(fn(i) { ys[i] })),
  )
}

///|
// Preserve the established convention across reference-set changes.
// Separately constructed, incomplete panels are handled by split_step.
// Require an actual unit, two distinct larger multiples and an observation
// distinguishable from division. Ambiguous panels use decimal semantics.
fn panel_steps(panel : Array[Array[Double]]) -> Array[Double?] {
  Array::makei(panel[0].length(), fn(j) {
    let column = panel.map(fn(row) { row[j] })
    for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
      let step = 1.0 / scale
      if !column.contains(step) {
        continue
      }
      let mut uniform = true
      let mut first = 0.0
      let mut distinct = false
      let mut witness = false
      for x in column {
        let ticks = (x * scale).round()
        if ticks > 1.0e6 || ticks * step != x {
          // Only reject this scale: 30 * 0.01 is not 3 * 0.1, for
          // example. A finer observed unit may reproduce every row.
          uniform = false
          break
        }
        if x > step {
          if first != 0.0 && first != x {
            distinct = true
          }
          first = x
          if ticks / scale != x {
            witness = true
          }
        }
      }
      if uniform && witness && distinct {
        return Some(step)
      }
    }
    None
  })
}

///|
// The exact dyadic product, unlike ticks/scale, is inside this value's
// rounding interval. An adjacent decimal cannot acquire its coefficient.
fn column_measurement(x : Double, unit : Double?) -> Precise {
  if unit is Some(step) {
    let ticks = (x / step).round()
    if ticks <= 1.0e6 && ticks * step == x {
      return precise(ticks).mul(precise(step))
    }
  }
  decimal_measurement(x)
}

///|
// In a mixed column use a *single* decimal coordinate system. Moving only
// target and whole ticks to a dyadic unit shifts the bound relative to
// off-grid peers (even across a one-ulp feasibility boundary).
fn mixed_measurement(
  x : Double,
  scale : Double,
  peers : Array[Array[Double]],
  j : Int32,
  input : Bool,
) -> Precise {
  let step = 1.0 / scale
  let n = (x * scale).round()
  let product = n * step
  let decimal = n / scale
  if n > 1.0e6 || product == decimal || (x != product && x != decimal) {
    return decimal_measurement(x)
  }
  let tighter = (product > decimal) == input
  if x == product {
    if !tighter && peers.any(fn(peer) { peer[j] == decimal }) {
      return decimal_measurement(x)
    }
    return precise(n).div(precise(scale))
  }
  if !tighter || !peers.any(fn(peer) { peer[j] == product }) {
    return decimal_measurement(x)
  }
  // Two adjacent spellings compete for the same tick. Keep the tighter
  // spelling on the tick and express the other in the original unit ratio.
  // Bound that displacement by its outer rounding edge so a third reading
  // immediately next to it cannot be overtaken.
  let nominal = decimal_measurement(x)
  let shifted = nominal.div(precise(step).mul(precise(scale)))
  let next = (x.reinterpret_as_int64() + (if input { -1L } else { 1L })).reinterpret_as_double()
  let edge = precise(x).add(precise(next)).div(precise(2.0))
  if (shifted.compare(edge) < 0) == input {
    edge
  } else {
    shifted
  }
}

///|
// Separately constructed tables may each contain too few observations to
// establish a unit. Never override an established evaluation convention.
// In a split column require the target itself and at least two distinct
// peers to reproduce a single explicit unit, including a product witness.
fn split_step(
  target : Double,
  peers : Array[Array[Double]],
  j : Int32,
) -> (Double?, Double?) {
  // A complete finer grid is stronger evidence than a coarser subset.
  // Save the first mixed candidate only as a fallback.
  let mut fallback : (Double?, Double?) = (None, None)
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    let step = 1.0 / scale
    let nt = (target * scale).round()
    if nt > 1.0e6 || nt * step != target {
      continue
    }
    let mut anchor = target == step
    let mut other = 0.0
    let mut distinct = false
    let mut witness = nt / scale != target
    let mut mixed = false
    for row in peers {
      let x = row[j]
      let n = (x * scale).round()
      if n > 1.0e6 || n * step != x {
        // An off-grid observation may bind even when no peer spells the
        // same tick by division. Preserve that decimal face as well.
        mixed = true
        continue
      }
      if x == step {
        anchor = true
      }
      if x != target {
        if other != 0.0 && other != x {
          distinct = true
        }
        other = x
      }
      if n / scale != x {
        witness = true
      }
    }
    if anchor && distinct && witness {
      if !mixed {
        return (Some(step), None)
      }
      if fallback is (None, None) {
        fallback = if nt / scale == target {
          (None, Some(scale))
        } else {
          (Some(step), None)
        }
      }
    }
  }
  fallback
}

///|
fn normalize_columns(
  row : Array[Double],
  peers : Array[Array[Double]],
  maxima : Array[Double],
  steps : Array[Double?],
  input : Bool,
) -> (Array[Precise], Array[Array[Precise]]) {
  let target = []
  let matrix : Array[Array[Precise]] = Array::makei(peers.length(), fn(_) { [] })
  for j, high in maxima {
    let divisor = precise(binary_scale(high))
    let (step, mixed) = match steps[j] {
      Some(_) => (steps[j], None)
      None => split_step(row[j], peers, j)
    }
    target.push(column_measurement(row[j], step).div(divisor))
    for i, peer in peers {
      let value = match mixed {
        Some(scale) => mixed_measurement(peer[j], scale, peers, j, input)
        None => column_measurement(peer[j], step)
      }
      matrix[i].push(value.div(divisor))
    }
  }
  (target, matrix)
}

///|
fn scale_panel(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
) -> Result[ScaledPanel, DeaError] {
  match compatible(data, reference) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if unit < 0 || unit >= data.size() {
    return Err(Invalid("evaluation row index outside dataset"))
  }
  let (dx, dy, rx, ry, sx, sy) = if data.same_conversion(reference) {
    (
      data.base_x,
      data.base_y,
      reference.base_x,
      reference.base_y,
      data.steps_x,
      data.steps_y,
    )
  } else {
    let cx = data.units_x.mapi(fn(j, u) { u == reference.units_x[j] })
    let cy = data.units_y.mapi(fn(j, u) { u == reference.units_y[j] })
    let x = common_basis(data.base_x, data.xs, cx)
    let y = common_basis(data.base_y, data.ys, cy)
    let (tx, ty) = measurement_steps(x, y)
    // Re-infer only in the columns compared in visible units. A selection
    // can still depend on its original panel's convention elsewhere.
    for j, shared in cx {
      if shared {
        tx[j] = data.steps_x[j]
      }
    }
    for j, shared in cy {
      if shared {
        ty[j] = data.steps_y[j]
      }
    }
    (
      x,
      y,
      common_basis(reference.base_x, reference.xs, cx),
      common_basis(reference.base_y, reference.ys, cy),
      tx,
      ty,
    )
  }
  let xscale = dx[unit].copy()
  let yscale = dy[unit].copy()
  let xmin = xscale.copy()
  let ymin = yscale.copy()
  for i in 0..<reference.size() {
    for j in 0..<xscale.length() {
      xscale[j] = xscale[j].max(rx[i][j])
      xmin[j] = xmin[j].min(rx[i][j])
    }
    for j in 0..<yscale.length() {
      yscale[j] = yscale[j].max(ry[i][j])
      ymin[j] = ymin[j].min(ry[i][j])
    }
  }
  let relative_x0 = dx[unit].mapi(fn(j, v) { v / xscale[j] })
  let relative_y0 = dy[unit].mapi(fn(j, v) { v / yscale[j] })
  for (high, low) in [(xscale, xmin), (yscale, ymin)] {
    for j in 0..<high.length() {
      if !spread_in_range(high[j] / low[j]) {
        return Err(Invalid("column dynamic range exceeds 1e6"))
      }
    }
  }
  let indices = undominated(rx, ry)
  let (x0, x) = normalize_columns(
    dx[unit],
    indices.map(fn(i) { rx[i] }),
    xscale,
    sx,
    true,
  )
  let (y0, y) = normalize_columns(
    dy[unit],
    indices.map(fn(i) { ry[i] }),
    yscale,
    sy,
    false,
  )
  Ok({ indices, x, y, x0, y0, relative_x0, relative_y0, })
}

///|
fn ScaledPanel::peer_weights(
  self : ScaledPanel,
  values : Array[Double],
  count : Int32,
) -> Array[Double] {
  let result = Array::make(count, 0.0)
  for k, index in self.indices {
    result[index] = values[k]
  }
  result
}

///|
fn projection(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  weights : Array[Double],
  factor : Double,
  iterations : Int32,
  output~ : Bool = false,
  refined~ : Bool = false,
) -> Result[RadialResult, DeaError] {
  if !finite(factor) || factor <= 0.0 {
    return Err(Numerical("invalid radial factor"))
  }
  let px = Array::make(data.input_count(), 0.0)
  let py = Array::make(data.output_count(), 0.0)
  for i in 0..<reference.size() {
    if !finite(weights[i]) || weights[i] < -1.0e-8 {
      return Err(Numerical("invalid peer weight"))
    }
    for j in 0..<px.length() {
      px[j] = px[j] + weights[i] * reference.xs[i][j]
    }
    for j in 0..<py.length() {
      py[j] = py[j] + weights[i] * reference.ys[i][j]
    }
  }
  let sx = []
  let sy = []
  let mut residual = 0.0
  for j in 0..<px.length() {
    let target = (if output { 1.0 } else { factor }) * data.xs[unit][j]
    let slack = target - px[j]
    if !finite(target) || !finite(px[j]) || !finite(slack) {
      return Err(Numerical("nonfinite input projection"))
    }
    sx.push(slack)
    residual = residual.max((-slack).max(0.0) / target)
  }
  for j in 0..<py.length() {
    // Measure feasibility relative to the radial target, not the unexpanded
    // observation: cancellation at a large phi must not magnify roundoff.
    let target = (if output { factor } else { 1.0 }) * data.ys[unit][j]
    let slack = py[j] - target
    if !finite(target) || !finite(py[j]) || !finite(slack) {
      return Err(Numerical("nonfinite output projection"))
    }
    sy.push(slack)
    residual = residual.max((-slack).max(0.0) / target)
  }
  if !finite(factor) || !finite(residual) || residual > 1.0e-6 {
    return Err(Numerical("peer projection failed residual validation"))
  }
  Ok({
    refinement: if refined {
      Some({
        source: data.labels,
        row: unit,
        factor,
        sx: sx.copy(),
        sy: sy.copy(),
      })
    } else {
      None
    },
    unit: data.labels[unit],
    factor,
    weights: weights.copy(),
    reference_names: reference.names(),
    projected_inputs: px,
    projected_outputs: py,
    input_slacks: sx,
    output_slacks: sy,
    residual,
    iterations,
  })
}

///|
#derive(Debug)
pub(all) enum Returns {
  CRS
  VRS
  NIRS
  NDRS
}

///|
pub extend Returns with @debug.Debug::{to_repr}

///|
fn returns_constraints(
  a : Array[Array[Precise]],
  b : Array[Precise],
  columns : Int32,
  peers : Int32,
  returns : Returns,
) -> Unit {
  let upper = match returns {
    VRS | NIRS => true
    _ => false
  }
  let lower = match returns {
    VRS | NDRS => true
    _ => false
  }
  if upper {
    a.push(
      Array::makei(columns, fn(j) { precise(if j < peers { 1.0 } else { 0.0 }) }),
    )
    b.push(precise(1.0))
  }
  if lower {
    a.push(
      Array::makei(columns, fn(j) {
        precise(if j < peers { -1.0 } else { 0.0 })
      }),
    )
    b.push(precise(-1.0))
  }
}

///|
/// Input-oriented radial efficiency against explicit reference technology.
pub fn input_radial(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  budget~ : Int32 = 10000,
) -> Result[RadialResult, DeaError] {
  solve_radial(data, unit, reference, returns, false, false, budget)
}

///|
fn solve_radial(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  output : Bool,
  refine : Bool,
  budget : Int32,
) -> Result[RadialResult, DeaError] {
  let p = match scale_panel(data, unit, reference) {
    Ok(p) => p
    Err(e) => return Err(e)
  }
  let n = p.indices.length()
  let a = []
  let b = []
  let slack_weights = []
  for j in 0..<data.input_count() {
    let row = p.x.map(fn(x) { x[j] })
    row.push(if output { precise(0.0) } else { p.x0[j].neg() })
    a.push(row)
    b.push(if output { p.x0[j] } else { precise(0.0) })
    if refine {
      slack_weights.push(slack_weight(p.x0[j]))
    }
  }
  for j in 0..<data.output_count() {
    let row = p.y.map(fn(y) { y[j].neg() })
    row.push(if output { p.y0[j] } else { precise(0.0) })
    a.push(row)
    b.push(if output { precise(0.0) } else { p.y0[j].neg() })
    if refine {
      slack_weights.push(slack_weight(p.y0[j]))
    }
  }
  returns_constraints(a, b, n + 1, n, returns)
  let c = Array::make(n + 1, 0.0)
  c[n] = if output { 1.0 } else { -1.0 }
  let sol = match solve_model(a, b, c, budget, slack_weights~) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  if (sol.objective - c[n] * sol.values[n]).abs() > 1.0e-7 {
    return Err(Numerical("objective mismatch"))
  }
  projection(
    data,
    unit,
    reference,
    p.peer_weights(sol.values, reference.size()),
    sol.values[n],
    sol.iterations,
    output~,
    refined=refine,
  )
}

///|
pub fn input_crs(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  budget~ : Int32 = 10000,
) -> Result[RadialResult, DeaError] {
  input_radial(data, unit, reference, CRS, budget~)
}

///|
/// Output-oriented expansion factor phi; reciprocal is the [0,1] self-reference score.
pub fn output_radial(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  returns : Returns,
  budget~ : Int32 = 10000,
) -> Result[RadialResult, DeaError] {
  solve_radial(data, unit, reference, returns, true, false, budget)
}
