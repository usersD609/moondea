///|
#derive(Debug)
pub(all) enum DeaError {
  Invalid(String)
  Infeasible
  Unbounded
  IterationLimit
  Numerical(String)
}

///|
struct Dataset {
  labels : Array[String]
  xs : Array[Array[Double]]
  ys : Array[Array[Double]]
  base_x : Array[Array[Double]]
  base_y : Array[Array[Double]]
  base_grid : MeasurementGrid
  visible_grid : MeasurementGrid
  units_x : Array[UnitScale]
  units_y : Array[UnitScale]
}

///|
fn finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn copy_matrix(a : Array[Array[Double]]) -> Array[Array[Double]] {
  a.map(fn(row) { row.copy() })
}

///|
fn valid_name(name : String) -> Bool {
  if name.length() > 128 {
    return false
  }
  for ch in name {
    if !ch.is_whitespace() {
      return true
    }
  }
  false
}

///|
fn validate_readings(
  inputs : Array[Double],
  outputs : Array[Double],
) -> Result[Unit, DeaError] {
  for row in [inputs, outputs] {
    for x in row {
      if !finite(x) || x < 1.0e-9 || x > 1.0e9 {
        return Err(Invalid("data must lie in [1.0e-9,1.0e9]"))
      }
    }
  }
  Ok(())
}

///|
/// Snapshot a strictly positive, finite dense panel. Limits protect tableau allocation.
pub fn Dataset::new(
  names : Array[String],
  inputs : Array[Array[Double]],
  outputs : Array[Array[Double]],
) -> Result[Dataset, DeaError] {
  let n = names.length()
  if n == 0 || n > 128 || inputs.length() != n || outputs.length() != n {
    return Err(Invalid("expected 1..128 consistently named rows"))
  }
  let m = inputs[0].length()
  let s = outputs[0].length()
  if m == 0 || s == 0 || m > 16 || s > 16 {
    return Err(Invalid("expected 1..16 inputs and outputs"))
  }
  for i in 0..<n {
    if !valid_name(names[i]) {
      return Err(Invalid("invalid unit name"))
    }
    for j in 0..<i {
      if names[j] == names[i] {
        return Err(Invalid("duplicate unit name"))
      }
    }
    if inputs[i].length() != m || outputs[i].length() != s {
      return Err(Invalid("ragged matrix"))
    }
    match validate_readings(inputs[i], outputs[i]) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  }
  let xs = copy_matrix(inputs)
  let ys = copy_matrix(outputs)
  let grid = measurement_grid(xs, ys)
  Ok({
    labels: names.copy(),
    xs,
    ys,
    base_x: xs,
    base_y: ys,
    base_grid: grid,
    visible_grid: grid,
    units_x: Array::make(m, unit_scale(1.0)),
    units_y: Array::make(s, unit_scale(1.0)),
  })
}

///|
pub fn Dataset::size(self : Dataset) -> Int32 {
  self.labels.length()
}

///|
pub fn Dataset::input_count(self : Dataset) -> Int32 {
  self.xs[0].length()
}

///|
pub fn Dataset::output_count(self : Dataset) -> Int32 {
  self.ys[0].length()
}

///|
pub fn Dataset::names(self : Dataset) -> Array[String] {
  self.labels.copy()
}

///|
pub fn Dataset::inputs(self : Dataset) -> Array[Array[Double]] {
  copy_matrix(self.xs)
}

///|
pub fn Dataset::outputs(self : Dataset) -> Array[Array[Double]] {
  copy_matrix(self.ys)
}

///|
/// Select a new independently owned reference cohort, preserving requested order.
pub fn Dataset::select(
  self : Dataset,
  indices : Array[Int32],
) -> Result[Dataset, DeaError] {
  if indices.length() == 0 || indices.length() > self.size() {
    return Err(Invalid("empty or oversized selection"))
  }
  // A validated panel already has unique names and valid rows. Check all
  // bounds first, as before, then reject repeated indices in linear time.
  for i in indices {
    if i < 0 || i >= self.size() {
      return Err(Invalid("row index outside dataset"))
    }
  }
  let seen = Array::make(self.size(), false)
  for i in indices {
    if seen[i] {
      return Err(Invalid("duplicate unit name"))
    }
    seen[i] = true
  }
  // The measurement grids describe the original cohort, not the subset.
  // Keep them even when every selected row is in a different position.
  Ok({
    ..self,
    labels: indices.map(fn(i) { self.labels[i] }),
    xs: indices.map(fn(i) { self.xs[i].copy() }),
    ys: indices.map(fn(i) { self.ys[i].copy() }),
    base_x: indices.map(fn(i) { self.base_x[i] }),
    base_y: indices.map(fn(i) { self.base_y[i] }),
  })
}

///|
pub extend DeaError with @debug.Debug::{to_repr}

///|
// Fast path when every column has the same conversion in both panels.
fn Dataset::same_conversion(self : Dataset, other : Dataset) -> Bool {
  self.units_x == other.units_x && self.units_y == other.units_y
}

///|
// Units cancel separately in each constraint. Reverting a whole panel to
// rounded values because one unrelated column differs can remove a face.
fn common_basis(
  original : Array[Array[Double]],
  visible : Array[Array[Double]],
  shared : Array[Bool],
) -> Array[Array[Double]] {
  if shared.all(fn(v) { v }) {
    return original
  }
  visible.mapi(fn(i, row) {
    row.mapi(fn(j, v) { if shared[j] { original[i][j] } else { v } })
  })
}
