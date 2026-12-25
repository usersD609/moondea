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
// A multiplication encoding needs a real unit observation and at least two
// distinct positive multiples beyond it. Searching arbitrary finer grids
// would also explain a one-ULP perturbation as an exact integer product.
fn product_scales(values : Array[Double]) -> Array[Double] {
  let scales = []
  for s = 10.0; s <= 1.0e9; s = s * 10.0 {
    let step = 1.0 / s
    if !values.contains(step) {
      continue
    }
    let mut first = 0.0
    for x in values {
      if x > step && (x * s).round() * step == x {
        if first != 0.0 && first != x {
          scales.push(s)
          break
        }
        first = x
      }
    }
  }
  scales
}

///|
fn column_measurement(
  x : Double,
  scales : Array[Double],
  observed : Array[Double],
) -> Precise {
  // A real unit and the column spread bound keep these ticks <= 10^6.
  // Don't reinterpret an off-grid value or collapse distinct observations.
  for s in scales {
    let ticks = (x * s).round()
    if ticks * (1.0 / s) == x {
      let canonical = ticks / s
      if canonical != x && !observed.contains(canonical) {
        // Two units can round products to opposite sides of the same
        // decimal. Neither reading then uniquely encodes that decimal.
        for other in scales {
          let count = (canonical * other).round()
          if count / other == canonical {
            let candidate = count * (1.0 / other)
            if candidate != x && observed.contains(candidate) {
              return decimal_measurement(x)
            }
          }
        }
        return precise(ticks).div(precise(s))
      }
      break
    }
  }
  decimal_measurement(x)
}

///|
fn normalize_columns(
  row : Array[Double],
  peers : Array[Array[Double]],
  maxima : Array[Double],
) -> (Array[Precise], Array[Array[Precise]]) {
  let target = []
  let matrix : Array[Array[Precise]] = Array::makei(peers.length(), fn(_) { [] })
  for j, high in maxima {
    let evidence = peers.map(fn(peer) { peer[j] })
    evidence.push(row[j])
    let scales = product_scales(evidence)
    let divisor = precise(binary_scale(high))
    let lift = fn(x : Double) {
      column_measurement(x, scales, evidence).div(divisor)
    }
    target.push(lift(row[j]))
    for i, peer in peers {
      matrix[i].push(lift(peer[j]))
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
  let common = data.same_conversion(reference)
  let dx = if common { data.base_x } else { data.xs }
  let dy = if common { data.base_y } else { data.ys }
  let rx = if common { reference.base_x } else { reference.xs }
  let ry = if common { reference.base_y } else { reference.ys }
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
  )
  let (y0, y) = normalize_columns(
    dy[unit],
    indices.map(fn(i) { ry[i] }),
    yscale,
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
