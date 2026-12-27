///|
pub struct PanelDiagnostics {
  observations : Int32
  inputs : Int32
  outputs : Int32
  duplicate_pairs : Array[(String, String)]
  input_spread : Array[Double]
  output_spread : Array[Double]
  within_solver_range : Bool
}

///|
// Allow just two adjacent binary64 values at the 10^6 boundary for
// conversion and division rounding. This is not a feasibility tolerance.
fn spread_in_range(ratio : Double) -> Bool {
  ratio <= (1.0e6.reinterpret_as_int64() + 2L).reinterpret_as_double()
}

///|
fn column_spread(rows : Array[Array[Double]]) -> Array[Double] {
  let low = rows[0].copy()
  let high = rows[0].copy()
  for row in rows {
    for j in 0..<row.length() {
      low[j] = low[j].min(row[j])
      high[j] = high[j].max(row[j])
    }
  }
  high.mapi(fn(j, v) { v / low[j] })
}

///|
/// Descriptive preflight only: duplicates and dynamic range are not statistical significance tests.
pub fn diagnose(data : Dataset) -> PanelDiagnostics {
  let duplicates = []
  for i in 0..<data.size() {
    for j in 0..<i {
      let mut equal = true
      for k in 0..<data.input_count() {
        if data.base_x[i][k] != data.base_x[j][k] {
          equal = false
        }
      }
      for k in 0..<data.output_count() {
        if data.base_y[i][k] != data.base_y[j][k] {
          equal = false
        }
      }
      if equal {
        duplicates.push((data.labels[j], data.labels[i]))
      }
    }
  }
  let xs = column_spread(data.base_x)
  let ys = column_spread(data.base_y)
  let mut within = true
  for row in [xs, ys] {
    for v in row {
      if !spread_in_range(v) {
        within = false
      }
    }
  }
  {
    observations: data.size(),
    inputs: data.input_count(),
    outputs: data.output_count(),
    duplicate_pairs: duplicates,
    input_spread: xs,
    output_spread: ys,
    within_solver_range: within,
  }
}

///|
// A positive dyadic product in canonical form. Keeping the odd part exact
// also lets independently converted panels compare their units without
// equating different products that happen to round to the same Double.
#derive(Eq)
priv struct UnitScale {
  odd : @bigint.BigInt
  power : Int32
}

///|
fn unit_scale(x : Double) -> UnitScale {
  let (mantissa, shift) = binary_parts(x)
  let zeros = mantissa.ctz()
  { odd: @bigint.BigInt::from_int64(mantissa >> zeros), power: shift + zeros, }
}

///|
fn UnitScale::times(self : UnitScale, x : Double) -> UnitScale {
  let factor = unit_scale(x)
  { odd: self.odd * factor.odd, power: self.power + factor.power, }
}

///|
// For in-range measurements only normal binary64 exponents are possible.
// Round once to nearest, ties to even. Since the product is odd, a set
// guard bit is an exact tie only when it is the sole discarded bit.
fn UnitScale::measurement(self : UnitScale) -> Double {
  let drop = self.odd.bit_length() - 53
  let significand = if drop <= 0 {
    self.odd.to_int64() << -drop
  } else {
    let top = (self.odd >> (drop - 1)).to_int64()
    let kept = top >> 1
    if (top & 1L) != 0L && (drop > 1 || (kept & 1L) != 0L) {
      kept + 1L
    } else {
      kept
    }
  }
  let exponent = self.power + drop + 52
  // Addition carries a rounded 2^53 significand into the next exponent.
  (((exponent + 1022).to_int64() << 52) + significand).reinterpret_as_double()
}

///|
/// Each visible value is the original measurement times the exact product
/// of binary64 conversion factors, rounded once before range validation.
pub fn Dataset::rescale(
  self : Dataset,
  input_factors : Array[Double],
  output_factors : Array[Double],
) -> Result[Dataset, DeaError] {
  if input_factors.length() != self.input_count() ||
    output_factors.length() != self.output_count() {
    return Err(Invalid("unit factor dimensions differ"))
  }
  for factors in [input_factors, output_factors] {
    for v in factors {
      if !finite(v) || v <= 0.0 {
        return Err(Invalid("unit factors must be finite and positive"))
      }
      // Two legal measurements differ by at most 10^18. Reject impossible
      // factors far outside that ratio before encoding a normal Double.
      if v < 1.0e-20 || v > 1.0e20 {
        return Err(Invalid("data must lie in [1.0e-9,1.0e9]"))
      }
    }
  }
  // Recompute visible measurements from the first panel, never from a
  // rounded intermediate. A common conversion cancels from each LP row.
  let units_x = self.units_x.mapi(fn(j, v) { v.times(input_factors[j]) })
  let units_y = self.units_y.mapi(fn(j, v) { v.times(output_factors[j]) })
  let x = self.base_x.map(fn(row) {
    row.mapi(fn(j, v) { units_x[j].times(v).measurement() })
  })
  let y = self.base_y.map(fn(row) {
    row.mapi(fn(j, v) { units_y[j].times(v).measurement() })
  })
  // Only the visible readings changed. Validate them before building the
  // one grid we need, in the original cohort's order (not the selection's).
  for i in 0..<self.size() {
    match validate_readings(x[i], y[i]) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  }
  fn converted_readings(
    columns : Array[MeasurementColumn],
    units : Array[UnitScale],
  ) -> Array[Array[Double]] {
    Array::makei(columns[0].readings.length(), fn(i) {
      columns.mapi(fn(j, c) { units[j].times(c.readings[i]).measurement() })
    })
  }
  let visible_grid = measurement_grid(
    converted_readings(self.base_grid.x, units_x),
    converted_readings(self.base_grid.y, units_y),
  )
  Ok({
    ..self,
    // A refinement belongs to one panel instance, even for a unit scale.
    labels: self.labels.copy(),
    xs: x,
    ys: y,
    visible_grid,
    units_x,
    units_y,
  })
}

///|
pub fn PanelDiagnostics::to_json(self : PanelDiagnostics) -> Json {
  Json::object({
    "observations": Json(self.observations),
    "inputs": Json(self.inputs),
    "outputs": Json(self.outputs),
    "duplicate_pairs": Json(self.duplicate_pairs),
    "input_spread": Json(self.input_spread),
    "output_spread": Json(self.output_spread),
    "within_solver_range": Json(self.within_solver_range),
  })
}
