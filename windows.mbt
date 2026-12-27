///|
/// Pool repeated observations with collision-free period/row identifiers.
pub fn pool_periods(
  periods : Array[Dataset],
  start : Int32,
  end : Int32,
) -> Result[Dataset, DeaError] {
  if start < 0 || end > periods.length() || start >= end || end - start > 32 {
    return Err(Invalid("invalid period window [start,end)"))
  }
  let names = []
  let x = []
  let y = []
  let base = periods[start]
  let cx = Array::make(base.input_count(), true)
  let cy = Array::make(base.output_count(), true)
  let base_x = []
  let base_y = []
  for t in start..<end {
    match compatible(base, periods[t]) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
    if names.length() + periods[t].size() > 128 {
      return Err(Invalid("pooled reference exceeds 128 rows"))
    }
    for j, u in periods[t].units_x {
      cx[j] = cx[j] && u == base.units_x[j]
    }
    for j, u in periods[t].units_y {
      cy[j] = cy[j] && u == base.units_y[j]
    }
    for i in 0..<periods[t].size() {
      base_x.push(periods[t].base_x[i])
      base_y.push(periods[t].base_y[i])
      let prefix = "p\{t}:r\{i}:"
      let label = periods[t].labels[i]
      // The prefix alone uniquely identifies the source row. Do not truncate UTF-16.
      names.push(
        if prefix.length() + label.length() <= 128 {
          prefix + label
        } else {
          prefix
        },
      )
      x.push(periods[t].xs[i].copy())
      y.push(periods[t].ys[i].copy())
    }
  }
  Dataset::new(names, x, y).map(fn(pool) {
    let originals_x = common_basis(base_x, pool.xs, cx)
    let originals_y = common_basis(base_y, pool.ys, cy)
    let single = end == start + 1
    // A column with different period conversions starts a new history at
    // its visible values. Other columns retain their exact products.
    {
      ..pool,
      base_x: originals_x,
      base_y: originals_y,
      base_grid: if single {
        base.base_grid
      } else {
        measurement_grid(originals_x, originals_y)
      },
      visible_grid: if single {
        base.visible_grid
      } else {
        pool.visible_grid
      },
      units_x: base.units_x.mapi(fn(j, u) {
        if cx[j] {
          u
        } else {
          unit_scale(1.0)
        }
      }),
      units_y: base.units_y.mapi(fn(j, u) {
        if cy[j] {
          u
        } else {
          unit_scale(1.0)
        }
      }),
    }
  })
}

///|
pub struct WindowResult {
  start : Int32
  end : Int32
  reference_count : Int32
  results : Array[Result[RadialResult, DeaError]]
}

///|
/// Evaluate each period against the trailing width periods, including the current one.
pub fn rolling_windows(
  periods : Array[Dataset],
  width : Int32,
  returns : Returns,
  output~ : Bool = false,
  budget~ : Int32 = 10000,
) -> Result[Array[WindowResult], DeaError] {
  if periods.length() == 0 ||
    periods.length() > 32 ||
    width < 1 ||
    width > periods.length() {
    return Err(Invalid("invalid rolling width or period count"))
  }
  let results = []
  for t in 0..<periods.length() {
    let start = (t + 1 - width).max(0)
    let reference = match pool_periods(periods, start, t + 1) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    results.push({
      start,
      end: t + 1,
      reference_count: reference.size(),
      results: evaluate(periods[t], reference, returns, output~, budget~),
    })
  }
  Ok(results)
}
