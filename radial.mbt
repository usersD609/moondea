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
  presolve : Int32
  indices : Array[Int32]
  mixtures : Array[Mixture]
  alternatives : Array[(Int32, Array[Precise])]
  blocked : Map[Int32, Array[Bool]]
  x : Array[Array[Precise]]
  y : Array[Array[Precise]]
  x0 : Array[Precise]
  y0 : Array[Precise]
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
// This filter is only for measurement evidence. It never removes a
// constraint or a peer from the optimization. A single-row comparison
// misses an observation strictly inside the free-disposal region of
// two others. Intersect the bounds on the share of the second peer.
fn measurement_frontier(
  xs : Array[Array[Double]],
  ys : Array[Array[Double]],
) -> Array[Int32] {
  let active = undominated(xs, ys)
  if active.length() < 3 {
    return active
  }
  let costs = active.map(fn(i) { [..xs[i], ..ys[i].map(fn(v) { -v })] })
  // A history row can share a supporting line with two more productive
  // rows. Do not promote it to a unit witness on account of roundoff:
  // require an independent strict improvement and certify the same
  // mixture in both decimal and binary coordinates.
  fn covered(t : Array[Double], a : Array[Double], b : Array[Double]) -> Bool {
    let better = for j, x in t {
      if a[j] < x && b[j] < x {
        break true
      }
    } nobreak {
      false
    }
    if !better {
      return false
    }
    fn decimal(x : Double) -> Precise {
      if x < 0.0 {
        decimal_measurement(-x).neg()
      } else {
        decimal_measurement(x)
      }
    }
    // A rounded weight is not symmetric under a reversal of the
    // endpoints. Intersect the feasible weight intervals exactly.
    let mut lower = precise(0.0)
    let mut upper = precise(1.0)
    for j, x in t {
      if a[j] <= x && b[j] <= x {
        continue
      }
      if a[j] >= x && b[j] >= x {
        return false
      }
      for measure in [decimal, precise] {
        let left = measure(a[j])
        let bound = measure(x).sub(left).div(measure(b[j]).sub(left))
        if a[j] > x {
          if bound.compare(lower) > 0 {
            lower = bound
          }
        } else if bound.compare(upper) < 0 {
          upper = bound
        }
        if lower.compare(upper) > 0 {
          return false
        }
      }
    }
    true
  }
  fn inside(t : Array[Double], a : Array[Double], b : Array[Double]) -> Bool {
    let mut lo = 0.0
    let mut hi = 1.0
    for j, x in t {
      if a[j] <= x && b[j] <= x {
        continue
      }
      if a[j] >= x && b[j] >= x {
        return false
      }
      let w = (x - a[j]) / (b[j] - a[j])
      if a[j] > x {
        lo = lo.max(w)
      } else {
        hi = hi.min(w)
      }
      if lo - hi > 1.0e-14 {
        return false
      }
    }
    // Use an exact certificate if the floating interval is too narrow.
    if lo >= hi {
      return covered(t, a, b)
    }
    let w = (lo + hi) / 2.0
    let mut strict = false
    for j, x in t {
      if a[j] == x && b[j] == x {
        continue
      }
      strict = true
      let mixed = (1.0 - w) * a[j] + w * b[j]
      if x - mixed <= 1.0e-14 * x.abs().max(mixed.abs()) {
        return covered(t, a, b)
      }
    }
    strict
  }
  let keep = []
  for i, t in costs {
    let hidden = for j, a in costs {
      if i == j {
        continue
      }
      let found = for k in 0..<j {
        if k != i && inside(t, a, costs[k]) {
          break true
        }
      } nobreak {
        false
      }
      if found {
        break true
      }
    } nobreak {
      false
    }
    if !hidden {
      keep.push(active[i])
    }
  }
  keep
}

///|
// Observation evidence outlives LP variables: pruning a dominated peer or
// leaving it out of a sensitivity run must not change the other coefficients.
priv struct MeasurementColumn {
  step : Double?
  readings : Array[Double]
  frontier : Array[Double]
  opposite : Array[Array[Double]]
}

///|
priv struct MeasurementGrid {
  x : Array[MeasurementColumn]
  y : Array[MeasurementColumn]
}

///|
fn measurement_grid(
  xs : Array[Array[Double]],
  ys : Array[Array[Double]],
) -> MeasurementGrid {
  let full = measurement_frontier(xs, ys)

  fn columns(
    rows : Array[Array[Double]],
    opposite : Array[Array[Double]],
    input : Bool,
  ) -> Array[MeasurementColumn] {
    // An observation weakly dominated in the measurements on this
    // side cannot supply the endpoints of a trade-off here merely by
    // improving its price on the opposite side. Ties and neighboring
    // readings may carry distinct evidence for the same tick.
    let active = if rows[0].length() < 2 || full.length() < 3 {
      full
    } else {
      // Adjacent spellings are independent evidence only when the
      // product matches an observed unit. An otherwise inferior row
      // cannot establish a new scale just by changing its price.
      let units = Array::makei(rows[0].length(), fn(j) {
        let markers = []
        for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
          if full.any(fn(i) { rows[i][j] == 1.0 / scale }) {
            markers.push(scale)
          }
        }
        markers
      })
      let reduced = full.filter(fn(i) {
        for k in full {
          let mut strict = false
          let mut tied = false
          let mut marker = false
          let weaker = for j, x in rows[i] {
            let delta = x.reinterpret_as_int64() -
              rows[k][j].reinterpret_as_int64()
            if delta == 0L {
              tied = true
              continue
            }
            strict = true
            if (if input { delta < 0L } else { delta > 0L }) {
              break false
            }
            if (delta >= -2L && delta <= 2L) ||
              binary_subdivision(x) ||
              units[j].any(fn(scale) { x == 1.0 / scale }) {
              marker = true
            }
            if (delta == 1L || delta == -1L) &&
              units[j].any(fn(scale) {
                let n = (x * scale).round()
                n <= 1.0e6 && n * (1.0 / scale) == x && n / scale == rows[k][j]
              }) {
              break false
            }
          } nobreak {
            true
          }
          if weaker && strict && !(tied && marker) {
            return false
          }
        }
        true
      })
      // A repeated observation is still one point on this side. It
      // cannot by itself establish a trade-off or remove the other
      // side's endpoint evidence. Keep all indices for the actual LP.
      if reduced.any(fn(i) { rows[i] != rows[reduced[0]] }) {
        reduced
      } else {
        full
      }
    }
    Array::makei(rows[0].length(), fn(j) {
      let readings = rows.map(fn(row) { row[j] })
      // A complete frontier grid takes precedence over inactive outliers.
      // If the only unit witness is inactive, try the entire column too.
      let frontier = if active.length() == readings.length() {
        readings
      } else {
        active.map(fn(i) { readings[i] })
      }
      let step = match panel_step(frontier) {
        None if active.length() < readings.length() => panel_step(readings)
        other => other
      }
      { step, readings, frontier, opposite, }
    })
  }
  { x: columns(xs, ys, true), y: columns(ys, xs, false), }
}

///|
// The full panels (including rows preserved by select) are stored in
// the opposite columns. Never splice pre-filtered frontiers: rounding
// a converted reading can change dominance and hence the row indices.
fn shared_grid(
  d : Dataset,
  cx : Array[Bool],
  cy : Array[Bool],
) -> MeasurementGrid {
  if !cx.contains(true) && !cy.contains(true) {
    return d.visible_grid
  }
  let base = d.base_grid
  let shown = d.visible_grid
  measurement_grid(
    common_basis(base.y[0].opposite, shown.y[0].opposite, cx),
    common_basis(base.x[0].opposite, shown.x[0].opposite, cy),
  )
}

///|
// Require an observed unit, two distinct larger multiples and a product
// distinguishable from division. Ambiguous panels use decimal semantics.
fn panel_step(column : Array[Double]) -> Double? {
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
}

///|
// Anchor the ratios of measured ticks to the target's decimal value. This
// is a common change of units on a uniform grid. On a partial grid it also
// keeps the target in the same coordinates as independent decimal peers.
fn tick_unit(target : Double, step : Double) -> Precise {
  let count = (target / step).round()
  if count <= 1.0e6 && count * step == target {
    decimal_measurement(target).div(precise(count))
  } else {
    // Never mix a dyadic unit with bounds represented in decimal.
    decimal_measurement(step)
  }
}

///|
fn tick_measurement(x : Double, step : Double, unit : Precise) -> Precise {
  let n = (x / step).round()
  let on_grid = n >= 1.0 && n <= 1.0e6
  let product = n * step
  if on_grid && x == product {
    return precise(n).mul(unit)
  }
  // Re-anchoring the unit at the target changes the coordinates of
  // fractional ticks too. Otherwise a point at 0.2 ticks can move off
  // a supporting plane shared with points at 1 and 7 ticks.
  let raw = decimal_measurement(x)
  let scaled = raw.mul(unit).div(decimal_measurement(step))
  if !on_grid {
    return scaled
  }
  let tick = precise(n).mul(unit)
  // The new tick can sit past an adjacent decimal. Preserve at least
  // half the signed gap, without collapsing either neighbor onto it.
  // On each side both candidate functions are strictly increasing.
  let gap = raw.sub(decimal_measurement(product))
  let bound = tick.add(gap.div(precise(2.0)))
  if (scaled.compare(bound) < 0) == (x > product) {
    bound
  } else {
    scaled
  }
}

///|
// In a mixed column use a *single* decimal coordinate system. Moving only
// target and whole ticks to a dyadic unit shifts the bound relative to
// off-grid peers (even across a one-ulp feasibility boundary).
fn mixed_measurement(
  x : Double,
  scale : Double,
  readings : Array[Double],
  input : Bool,
  frontier? : Array[Double],
) -> Precise {
  let step = 1.0 / scale
  let n = (x * scale).round()
  let product = n * step
  let decimal = n / scale
  if n > 1.0e6 || product == decimal || (x != product && x != decimal) {
    return decimal_measurement(x)
  }
  // Resolve aliases once against the original frontier, not the survivors
  // of a leave-one-out run. An inactive spelling cannot move an active one.
  let active = frontier.unwrap_or(readings)
  let p = active.contains(product)
  let d = active.contains(decimal)
  let above = product > decimal
  let product_wins = if p != d {
    p
  } else {
    readings.contains(product) &&
    (!readings.contains(decimal) || above == input)
  }
  if !product_wins {
    return decimal_measurement(x)
  }
  if x == product {
    return precise(n).div(precise(scale))
  }
  // The other spelling remains on its original side of the tick, bounded
  // by its outer rounding edge so a third reading cannot be overtaken.
  let nominal = decimal_measurement(x)
  let shifted = nominal.div(precise(step).mul(precise(scale)))
  let next = (x.reinterpret_as_int64() + (if above { -1L } else { 1L })).reinterpret_as_double()
  let edge = precise(x).add(precise(next)).div(precise(2.0))
  if (shifted.compare(edge) < 0) == above {
    edge
  } else {
    shifted
  }
}

///|
priv enum ColumnRule {
  Literal
  // A plausible unit was vetoed by the current face. It is literal
  // unless joint support proves that the conflicting rows cannot bind.
  Deferred
  Measured(Double, Precise)
  Mixed(Double)
  // An exact decimal target sits between two measured peers. Preserve
  // both spellings of the target tick while calibrating the other ticks.
  Interval(Double, Double)
  // Exact rescaling of a proportional reference axis. Bounds stay in
  // their own units, including when one of the limits is looser.
  Converted(UnitTransform, Precise, MeasurementColumn, ColumnRule, Double)
}

///|
fn common_spacing(target : Int32, counts : Array[Int32]) -> Int32 {
  let mut spacing = target
  for count in counts {
    let mut n = count
    while n != 0 {
      let next = spacing % n
      spacing = n
      n = next
    }
  }
  spacing
}

///|
fn primitive_spacing(target : Int32, counts : Array[Int32]) -> Bool {
  common_spacing(target, counts) == 1
}

///|
// A common power of two just shifts the binary exponent. Strip it
// before deciding whether a product midpoint has independent spacing.
fn dyadic_spacing(a : Int32, b : Int32, t : Int32) -> Bool {
  let spacing = common_spacing(t, [a, b])
  spacing > 0 && (spacing & (spacing - 1)) == 0
}

///|
// Only binary subdivisions of supported decimal units are candidates.
fn binary_subdivision(unit : Double) -> Bool {
  for base = unit * 2.0; base > 0.0 && base <= 0.1; base = base * 2.0 {
    let scale = (1.0 / base).round()
    if scale <= 1.0e9 && 1.0 / scale == base {
      let mut q = scale.to_int()
      while q % 10 == 0 {
        q = q / 10
      }
      if q == 1 {
        return true
      }
    }
  }
  false
}

///|
// An otherwise literal frontier does not acquire a new resolution
// solely because a dominated row spells the unit of a product target.
fn inactive_marker(
  col : MeasurementColumn,
  target : Double,
  step : Double,
) -> Bool {
  let scale = (1.0 / step).round()
  target != step &&
  (target * scale).round() / scale != target &&
  col.readings.contains(step) &&
  !col.frontier.contains(step) &&
  // A neighboring spelling of the bound is not a bracketing
  // endpoint. Require distinct literal ticks on both sides or the
  // supporting unit can disappear when that neighbor changes price.
  col.frontier.any(fn(x) { x < (target * scale).round() / scale }) &&
  col.frontier.any(fn(x) { x > (target * scale).round() / scale }) &&
  col.frontier.all(fn(x) { x == target || (x * scale).round() / scale == x })
}

///|
// Evidence for the decimal center must survive both ways of undoing
// the unit and a binary change of units, without rounding to integers.
fn reversible_counts(
  lo : Double,
  target : Double,
  hi : Double,
  scale : Double,
) -> Bool {
  let step = 1.0 / scale
  [lo, target, hi].all(fn(v) {
    let n = (v * scale).round()
    v * scale == n &&
    v / step == n &&
    decimal_measurement(v * 2.0).compare(
      decimal_measurement(v).mul(precise(2.0)),
    ) ==
    0
  })
}

///|
// Separately constructed tables may each contain too few observations to
// establish a unit. Never override an established evaluation convention.
// In a split column require independent peers and a product witness.
// Without an explicit marker, test the frontier interval and spacing.
fn split_step(
  j : Int32,
  row : Array[Double],
  columns : Array[MeasurementColumn],
  face : Array[Int32],
  input : Bool,
) -> ColumnRule {
  let target = row[j]
  let readings = columns[j].readings
  // A complete grid wins. Among partial grids prefer product evidence
  // on the original frontier. Inactive readings may establish a unit,
  // but cannot outvote an established unit merely by being numerous.
  let mut priority = -1
  let mut frontier_support = 0
  let mut support = 0
  let mut fallback : ColumnRule = Literal
  let mut inferred : ColumnRule = Literal
  let mut reference_only : ColumnRule = Literal
  let mut below = 0.0
  let mut above = 0.0
  for x in columns[j].frontier {
    if x < target && x > below {
      below = x
    }
    if x > target && (above == 0.0 || x < above) {
      above = x
    }
  }
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    let step = 1.0 / scale
    let nt = (target * scale).round()
    // For a witnessed unit use the immediate frontier neighbours. On
    // an unmarked interval seek the adjacent *ticks*. A fractional peer
    // between them still constrains the LP, but does not become a new
    // unit witness when the bound moves past that peer's exact reading.
    if inferred is Literal &&
      nt >= 1.0 &&
      nt <= 1.0e6 &&
      below > 0.0 &&
      above > 0.0 {
      // An intermediate tick cannot erase the certificate supplied by
      // an existing bracketing pair. Look up the corresponding upper
      // endpoint for each lower one; no quadratic search over pairs.
      if fallback is Literal &&
        (!readings.contains(step) || inactive_marker(columns[j], target, step)) &&
        nt * step == target &&
        nt / scale != target {
        let ticks : Map[Int32, Bool] = Map([])
        for x in columns[j].frontier {
          let n = (x * scale).round()
          if n <= 1.0e6 && n * step == x && n / scale == x {
            ticks[n.to_int()] = true
          }
        }
        for x in columns[j].frontier {
          if x >= target {
            continue
          }
          let a = (x * scale).round().to_int()
          let b = 2 * nt.to_int() - a
          // A coarser observed unit can also identify its own half
          // step even when the high endpoint is the decimal spelling.
          // This witness survives an exact binary exponent shift.
          // Both endpoints must still be plain decimal ticks, and
          // the observed unit must reproduce the product midpoint.
          let half = a >= 10 &&
            a % 10 == 0 &&
            ((a / 10) & (a / 10 - 1)) == 0 &&
            b % a == 0 &&
            b / a % 2 == 0 &&
            nt / a.to_double() * x == target &&
            columns[j].frontier.all(fn(v) {
              v == target || (v * scale).round() / scale == v
            })
          if ticks.contains(a) &&
            ticks.contains(b) &&
            (
              half ||
              (
                (a % 10 != 0 || b % 10 != 0) &&
                (dyadic_spacing(a, b, nt.to_int()) || a % 5 != 0 || b % 5 != 0)
              )
            ) {
            inferred = Measured(step, tick_unit(target, step))
            break
          }
        }
      }
      let marked = readings.contains(step) &&
        !inactive_marker(columns[j], target, step)
      let mut lo = below
      let mut hi = above
      // A unit and its product can certify the exact midpoint even
      // when a third observation is closer to the target. The inverse
      // checks below still have to hold at all three readings.
      if marked &&
        nt > 1.0 &&
        nt / scale == target &&
        nt * step != target &&
        columns[j].frontier.contains(step) {
        let high = 2.0 * nt - 1.0
        let product = high * step
        if high <= 1.0e6 &&
          product != high / scale &&
          columns[j].frontier.contains(product) &&
          reversible_counts(step, target, product, scale) {
          lo = step
          hi = product
        }
      }
      if !marked {
        lo = 0.0
        hi = 0.0
        for x in columns[j].frontier {
          let n = (x * scale).round()
          // The other spelling of this bound is not an independent
          // endpoint and must not hide a real bracketing product.
          if n > 1.0e6 || n * step != x || (n == nt && nt / scale == target) {
            continue
          }
          if x < target && x > lo {
            lo = x
          }
          if x > target && (hi == 0.0 || x < hi) {
            hi = x
          }
        }
      }
      // The closest pair of ticks need not contain the product
      // witness. A feasible endpoint is not displaced by an additional
      // interior tick which can take zero weight.
      if !marked &&
        lo > 0.0 &&
        hi > 0.0 &&
        (lo * scale).round() / scale == lo &&
        (hi * scale).round() / scale == hi {
        let mut lower_product = 0.0
        let mut upper_product = 0.0
        for x in columns[j].frontier {
          let n = (x * scale).round()
          if n > 1.0e6 ||
            n * step != x ||
            n / scale == x ||
            (n == nt && nt / scale == target) {
            continue
          }
          if x < target && x > lower_product {
            lower_product = x
          }
          if x > target && (upper_product == 0.0 || x < upper_product) {
            upper_product = x
          }
        }
        if lower_product > 0.0 {
          lo = lower_product
        }
        if upper_product > 0.0 {
          hi = upper_product
        }
      }
      let a = (lo * scale).round()
      let b = (hi * scale).round()
      if lo > 0.0 && hi > 0.0 && b <= 1.0e6 && a * step == lo && b * step == hi {
        let primitive = fallback is Literal &&
          !marked &&
          nt * step == target &&
          nt / scale != target &&
          (
            primitive_spacing(nt.to_int(), [a.to_int(), b.to_int()]) ||
            // A binary rescaling of an observed
            // decimal interval does not need an intermediate tick to
            // reduce the common divisor of the endpoint counts.
            (
              (a.to_int() % 10 != 0 || b.to_int() % 10 != 0) &&
              a / scale == lo &&
              b / scale == hi &&
              nt.to_int() % 10 != 0 &&
              // An observed marker corroborates an odd common divisor
              // unless both ends can come from halving a coarser unit.
              (
                dyadic_spacing(a.to_int(), b.to_int(), nt.to_int()) ||
                (
                  readings.contains(step) &&
                  (a.to_int() % 5 != 0 || b.to_int() % 5 != 0)
                )
              )
            ) ||
            (
            // Doubling a primitive grid preserves its product midpoint.
            // Decimal refinement of two adjacent ticks does not: its
            // endpoints are both multiples of ten on the finer grid.
              (a.to_int() % 10 != 0 || b.to_int() % 10 != 0) &&
              // The endpoints and the product identify the midpoint.
              // A fractional third observation need not share their unit.
              a + b == 2.0 * nt &&
              (
                dyadic_spacing(a.to_int(), b.to_int(), nt.to_int()) ||
                // A shared factor five can be introduced by
                // halving decimal readings. It is not independent
                // evidence of finer resolution on the scaled axis.
                a.to_int() % 5 != 0 ||
                b.to_int() % 5 != 0
              ) &&
              a / scale == lo &&
              b / scale == hi
            )
          )
        if primitive ||
          (
          // Multiples of ten usually signal a spurious finer grid.
          // If neither endpoint is the decimal spelling, both are
          // independent products. An exact decimal midpoint between
          // them has the same evidence before and after halving.
            (
              a.to_int() % 10 != 0 ||
              b.to_int() % 10 != 0 ||
              (
                a / scale != lo &&
                b / scale != hi &&
                // Do not infer a finer unit from a reading adjacent
                // to a separately observed literal of the same tick.
                !readings.contains(a / scale) &&
                !readings.contains(b / scale) &&
                // Keep the endpoint evidence for the entire center
                // tick, including both spellings and their neighbors.
                // The bound itself is never rounded to this tick.
                a + b == 2.0 * nt &&
                // Offsets on opposite sides may be a literal
                // interpolation. Two products displaced in the same
                // direction can also support a finer grid, unless the
                // exact binary center conflicts with a literal marker.
                (
                  (
                    (a / scale < lo) == (b / scale < hi) &&
                    precise(lo)
                    .add(precise(hi))
                    .compare(precise(nt * step).mul(precise(2.0))) !=
                    0
                  ) ||
                  !decimal_section(lo, nt * step, hi, input)
                ) &&
                // Never promote a finer product grid past a displaced
                // decimal midpoint certified at the coarser resolution.
                // Resolve this conflict at the exact binary midpoint,
                // not only when evaluating that one limit. Otherwise
                // a stricter decimal tick could pass using a subdivision
                // that the very next (looser) reading rejects.
                !displaced_section(lo, hi, input) &&
                // A separately observed coarser unit takes precedence
                // over a subdivision fitted only at this exact bound.
                (for base = 10.0; base < scale; base = base * 10.0 {
                  if readings.contains(1.0 / base) {
                    break false
                  }
                } nobreak {
                  true
                })
              )
            ) &&
            (a / scale != lo || b / scale != hi)
          ) {
          // When the lower tick itself is the unit it fixes the
          // product spelling. A distant marker is not an endpoint.
          // An interval can override a more distant marker only when
          // it independently certifies the bound as its exact center.
          // The same evidence is valid with a marker at the lower
          // endpoint if both inverse operations recover *all* counts
          // and scaling by two does not change the decimal readings.
          let midpoint = a + b == 2.0 * nt
          let corroborated = midpoint &&
            reversible_counts(lo, target, hi, scale)
          inferred = if (
              (lo != step && (!columns[j].frontier.contains(step) || midpoint)) ||
              corroborated
            ) &&
            nt / scale == target &&
            nt * step != target {
            Interval(step, nt)
          } else {
            Measured(step, tick_unit(target, step))
          }
        }
      }
    }
    // A decimal spelling at one endpoint and a product at the
    // other can also identify a unit. Require both spellings to
    // agree at the tick. Preserve that same interpolation for the
    // immediately looser bound, retaining its actual decimal slack.
    if inferred is Literal &&
      fallback is Literal &&
      below > 0.0 &&
      above > 0.0 &&
      nt * step == nt / scale &&
      (
        target == nt / scale ||
        target.reinterpret_as_int64() - (nt / scale).reinterpret_as_int64() ==
        (if input { 1L } else { -1L })
      ) &&
      !readings.contains(step) {
      let a = (below * scale).round()
      let b = (above * scale).round()
      if a > 0.0 &&
        b <= 1.0e6 &&
        a < nt &&
        nt < b &&
        primitive_spacing(nt.to_int(), [a.to_int(), b.to_int()]) &&
        (
          (a / scale == below && b * step == above && b / scale != above) ||
          (a * step == below && a / scale != below && b / scale == above)
        ) {
        inferred = Mixed(scale)
      }
    }
    if nt > 1.0e6 || nt * step != target {
      // A literal tick and a neighboring off-grid bound must give an
      // inactive marker the same vote. If an active adjacent reading
      // disqualifies that marker, it cannot reappear between ticks.
      if reference_only is Literal &&
        nt >= 1.0 &&
        nt <= 1.0e6 &&
        readings.contains(step) &&
        reference_grid(readings, face, target, scale, step) &&
        // A product observed only on a dominated row cannot shift an
        // otherwise literal frontier past a decimal budget.
        !(nt / scale == target &&
        columns[j].frontier.all(fn(v) {
          v == target || (v * scale).round() / scale == v
        })) &&
        (
          nt * step != nt / scale ||
          supports_ticks(j, row, columns, face, step, input, at=nt * step)
        ) {
        // A competing literal between the two ticks must retain its
        // own value. An inactive unit marker alone cannot bracket the
        // target: require a product and real ticks on the frontier.
        // A closer, uninformative tick must not turn a complete
        // marker-to-product section into a literal interval. Keep
        // the same exception for corroborated midpoints as above.
        reference_only = if nt / scale == target &&
          (
            !columns[j].frontier.contains(step) ||
            below != step ||
            // A dyadic bracket with a separate interior tick is also
            // witnessed after halving the column. The marker on its
            // doubled copy must not erase that interval. Two endpoints
            // alone are not enough to move a strict product limit.
            columns[j].frontier.any(fn(hi) {
              let count = (hi * scale).round()
              if hi <= target ||
                count > 1.0e6 ||
                hi == count / scale ||
                hi != count * step {
                return false
              }
              let span = count.to_int() - 1
              span > 0 &&
              (span & (span - 1)) == 0 &&
              columns[j].frontier.any(fn(v) {
                v > target && v < hi && (v * scale).round() / scale == v
              })
            }) ||
            (
              above > 0.0 &&
              reversible_counts(below, target, above, scale) &&
              1.0 + (above * scale).round() == nt * 2.0
            )
          ) &&
          bracketing_ticks(columns[j].frontier, target, scale, step) {
          Interval(step, nt)
        } else {
          Measured(step, decimal_measurement(step))
        }
      }
      continue
    }
    let mut anchor = target == step
    let ticks : Map[Int32, Bool] = Map([])
    let mut witness = nt / scale != target
    let mut mixed = false
    for x in readings {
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
        ticks[n.to_int()] = true
      }
      if n / scale != x {
        witness = true
      }
    }
    // Infer primitive spacing from the frontier, not the row list.
    // An inferior fractional observation cannot break a complete fit,
    // nor can an extra multiple manufacture a smaller common divisor.
    if !anchor && witness && inferred is Literal && below > 0.0 && above > 0.0 {
      let counts = []
      let mut product = nt / scale != target
      for x in columns[j].frontier {
        let count = (x * scale).round()
        if count > 1.0e6 || count * step != x {
          product = false
          break
        }
        product = product || count / scale != x
        counts.push(count.to_int())
      }
      // A binary exponent shift preserves the unit. Test the whole
      // bracketing set in linear time; an additional interior tick
      // must not hide the witnesses at either extreme.
      let spacing = common_spacing(nt.to_int(), counts)
      if product &&
        (
          spacing == 1 ||
          (
            nt / scale != target &&
            nt.to_int() % 10 != 0 &&
            counts.any(fn(k) { k != nt.to_int() && k % 10 != 0 }) &&
            (spacing & (spacing - 1)) == 0
          )
        ) {
        inferred = Measured(step, tick_unit(target, step))
      }
    }
    // A product pair may fit multiple decimal resolutions.
    // If the coarse spacing misses the target, a complete finer fit
    // witnessed by a peer and the target wins. Do not reinterpret a
    // literal tick or displace a separately observed unit.
    if inferred is Measured(coarse, _) &&
      coarse > step &&
      // Repeatedly appending zeros can spuriously turn a one-ulp
      // perturbation into a product tick. Beyond the next subdivision
      // require a primitive bracket anchored at the coarse unit (checked
      // below), a new fractional reading or two product witnesses.
      (
        below == coarse ||
        (coarse * scale).round() <= 10.0 ||
        // Two observed consecutive multiples independently identify
        // their half-step even if the target is a rounded product.
        (above == below * 2.0 && target == below * 1.5) ||
        columns[j].frontier.any(fn(x) {
          x != target && (x / coarse).round() * coarse != x
        }) ||
        (
          columns[j].frontier.any(fn(x) {
            x < target && (x * scale).round() / scale != x
          }) &&
          columns[j].frontier.any(fn(x) {
            x > target && (x * scale).round() / scale != x
          })
        )
      ) &&
      fallback is Literal &&
      !anchor &&
      (target / coarse).round() * coarse != target &&
      nt / scale != target &&
      below > 0.0 &&
      above > 0.0 &&
      columns[j].frontier.all(fn(x) {
        let n = (x * scale).round()
        n <= 1.0e6 && n * step == x
      }) &&
      // If the coarse unit is itself the lower endpoint, the fine
      // counts of the two peers and the target can identify a primitive
      // subdivision. A separate coarse marker still takes priority.
      (
        !readings.contains(coarse) ||
        (
          below == coarse &&
          nt.to_int() % 10 != 0 &&
          primitive_spacing(nt.to_int(), [
            (below * scale).round().to_int(),
            (above * scale).round().to_int(),
          ])
        )
      ) &&
      columns[j].frontier.any(fn(x) {
        x != target && (x * scale).round() / scale != x
      }) {
      inferred = Measured(step, tick_unit(target, step))
    }
    if !anchor || ticks.length() < 2 || !witness {
      continue
    }
    // A dominated off-grid row cannot make corroborated frontier
    // readings ambiguous just because the target is now an exact tick.
    // A marker that exists only in dominated history cannot turn
    // a pair of literal endpoints into product evidence. Keep the
    // same rule as for the active observations on their own.
    if inactive_marker(columns[j], target, step) {
      continue
    }
    if !mixed || complete_reference_grid(columns[j].frontier, target, step) {
      return Measured(step, tick_unit(target, step))
    }
    if fallback is Literal {
      fallback = Deferred
    }
    let active : Map[Int32, Bool] = Map([])
    let mut product = nt / scale != target
    for x in columns[j].frontier {
      let n = (x * scale).round()
      if x != target && n <= 1.0e6 && n * step == x {
        active[n.to_int()] = true
        if n / scale != x {
          product = true
        }
      }
    }
    let rank = if product { 1 } else { 0 }
    let better = rank > priority ||
      (
        rank == priority &&
        (
          active.length() > frontier_support ||
          (active.length() == frontier_support && ticks.length() > support)
        )
      )
    if better && supports_ticks(j, row, columns, face, step, input) {
      priority = rank
      frontier_support = active.length()
      support = ticks.length()
      fallback = if nt / scale == target {
        Mixed(scale)
      } else {
        Measured(step, tick_unit(target, step))
      }
    }
  }
  // A half-unit is weaker evidence than a decimal grid. Require an
  // observed lower anchor and an independent product above the target.
  // Unrelated rows do not participate in this certificate, but remain
  // in the joint feasibility check and in the actual optimization.
  fn between_ticks(rule : ColumnRule) -> Bool {
    match rule {
      Literal => true
      Measured(step, _) =>
        (target / step).round() * step != target &&
        (target / step).round() / (1.0 / step).round() != target
      _ => false
    }
  }
  // Only refine a pre-existing grid when its bound is between ticks
  // and an independent bracket supports the finer subdivision.
  let uncalibrated = inferred is Literal && reference_only is Literal
  let between = between_ticks(inferred) && between_ticks(reference_only)
  // A distant tick can give an unmarked finer grid an apparent
  // product witness. Prefer the directly observed unit if that grid
  // misses a nearer product bracketing the target.
  let skipped = match inferred {
    Measured(step, _) =>
      !readings.contains(step) &&
      (
        (below / step).round() * step != below ||
        (above / step).round() * step != above ||
        (
          !((target / step).round() * step == target &&
          (target / step).round() / (1.0 / step).round() != target &&
          [below, above].any(fn(v) {
            (v / step).round() / (1.0 / step).round() != v
          })) &&
          columns[j].frontier.any(fn(v) {
            v != target &&
            (v / step).round() * step != v &&
            (v * (1.0 / step).round()).round() / (1.0 / step).round() != v
          })
        )
      )
    _ => false
  }
  // A partial decimal marker can match the target but miss the peer
  // product that defines its bracket. It must not veto a subdivision
  // corroborated by that product. Complete grids already returned above.
  if (between || (skipped && reference_only is Literal && fallback is Literal)) &&
    below > 0.0 &&
    above > 0.0 {
    let mut unit = 0.0
    let checked : Array[Double] = []
    for v in columns[j].frontier {
      if v <= unit || v >= target || v > 0.05 {
        continue
      }
      let count = (target / v).round()
      if count > 1.0e6 || count * v != target || !binary_subdivision(v) {
        continue
      }
      if checked.contains(v) {
        continue
      }
      checked.push(v)
      if columns[j].frontier.any(fn(x) {
          if x <= target {
            return false
          }
          let high = (x / v).round()
          high <= 1.0e6 &&
          high * v == x &&
          (
          // A directly observed subdivision also fixes the unit when
          // two decimal endpoints bracket a displaced product exactly.
            (
              count / (1.0 / v).round() != target &&
              columns[j].frontier.any(fn(y) {
                let low = 2.0 * count - high
                low > 1.0 &&
                low * v == y &&
                low / (1.0 / v).round() == y &&
                high / (1.0 / v).round() == x
              })
            ) ||
            (
              primitive_spacing(count.to_int(), [high.to_int()]) &&
              decimal_measurement(v)
              .mul(precise(high))
              .compare(decimal_measurement(x)) !=
              0
            )
          )
        }) {
        unit = v
      }
    }
    if unit > 0.0 {
      let ticks = (1.0 / unit).round()
      if (target / unit).round() / ticks == target {
        return Mixed(ticks)
      }
      return Measured(unit, tick_unit(target, unit))
    }
    // A finer scale picked up from an unrelated outer observation
    // cannot invalidate a nearer, independently witnessed bracket.
    if !between && !skipped {
      return inferred
    }
    // An off-grid peer cannot invalidate a bracket formed by other
    // frontier observations. Test a pair of independent witnesses, not
    // just the nearest or outermost pair: adding a peer on either side
    // must not erase the certificate. All rows remain in the LP.
    for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
      for ticks = 2.0 * scale
          ticks <= 1.0e9 && above * ticks <= 1.0e6
          ticks = ticks * 2.0 {
        let step = 1.0 / ticks
        let count = (target * ticks).round()
        // The two witnesses, not the exact spelling of the bound,
        // establish the unit. Preserve that evidence on either side.
        let on_tick = count * step == target || count / ticks == target
        let delta = target.reinterpret_as_int64() -
          (count / ticks).reinterpret_as_int64()
        if !on_tick && (delta < -1L || delta > 1L) {
          continue
        }
        let lows = []
        let highs = []
        for x in columns[j].frontier {
          let n = (x * ticks).round()
          if n > 1.0e6 || n * step != x {
            continue
          }
          if n < count {
            lows.push(n)
          } else if n > count {
            highs.push(n)
          }
        }
        // Do not replace an established product by a subdivision
        // inferred solely from an unrelated fractional reading.
        let witnessed = lows.any(fn(low) {
          highs.any(fn(high) {
            let product = high / ticks != high * step ||
              low / ticks != low * step
            if !product {
              if !on_tick ||
                !uncalibrated ||
                count / ticks == target ||
                (low > 1.0 && count.to_int() % 2 == 0) {
                return false
              }
              let anchor = low * step == 1.0 / scale ||
                binary_subdivision(low * step)
              let interior = high - low > 2.0 &&
                low.to_int() % 2 == 0 &&
                high.to_int() % 2 == 0 &&
                count.to_int() % 2 == 1
              if !anchor && !interior {
                return false
              }
            }
            primitive_spacing(count.to_int(), [low.to_int(), high.to_int()]) &&
            (low != 1.0 || primitive_spacing(count.to_int(), [high.to_int()]))
          })
        })
        if !witnessed {
          continue
        }
        if !on_tick {
          return Interval(step, count)
        }
        if count / ticks == target {
          if count * step != target {
            return Interval(step, count)
          }
          return Mixed(ticks)
        }
        return Measured(step, tick_unit(target, step))
      }
    }
  }
  // A finer, partial marker need not reproduce the local product
  // pair. Prefer the common unit witnessed by both endpoints and
  // the bound. A marker that covers the entire frontier won earlier.
  let partial_unit = match fallback {
    Mixed(scale) => 1.0 / scale
    Measured(step, _) => step
    _ => 0.0
  }
  if inferred is Measured(unit, _) &&
    partial_unit > 0.0 &&
    unit > partial_unit &&
    (target / unit).round() * unit == target &&
    [below, above].all(fn(v) {
      let n = (v / unit).round()
      n > 0.0 && n <= 1.0e6 && n * unit == v
    }) &&
    [below, above].any(fn(v) {
      (v / unit).round() / (1.0 / unit).round() != v &&
      (v / partial_unit).round() * partial_unit != v
    }) {
    return inferred
  }
  // A partial decimal marker must not displace an independent
  // product grid covering both the target and the full frontier.
  if inferred is Measured(unit, _) &&
    (target / unit).round() * unit == target &&
    columns[j].frontier.all(fn(v) { (v / unit).round() * unit == v }) &&
    columns[j].frontier.any(fn(v) {
      v != target && (v / unit).round() / (1.0 / unit).round() != v
    }) {
    return inferred
  }
  match fallback {
    Measured(_, _) | Mixed(_) | Interval(_, _) | Converted(_, _, _, _, _) =>
      fallback
    Literal | Deferred =>
      if inferred is Measured(_, _) ||
        inferred is Interval(_, _) ||
        inferred is Mixed(_) {
        inferred
      } else if reference_only is Literal {
        fallback
      } else {
        reference_only
      }
  }
}

///|
fn reference_grid(
  readings : Array[Double],
  face : Array[Int32],
  target : Double,
  scale : Double,
  step : Double,
) -> Bool {
  bracketing_ticks(readings, target, scale, step, face~) ||
  complete_reference_grid(readings, target, step)
}

///|
fn bracketing_ticks(
  readings : Array[Double],
  target : Double,
  scale : Double,
  step : Double,
  face? : Array[Int32],
) -> Bool {
  let mut lower = false
  let mut upper = false
  let mut product = false
  let size = match face {
    Some(indices) => indices.length()
    None => readings.length()
  }
  for i in 0..<size {
    let v = match face {
      Some(indices) => readings[indices[i]]
      None => readings[i]
    }
    let n = (v * scale).round()
    if v == target || n > 1.0e6 || n * step != v {
      continue
    }
    lower = lower || v < target
    upper = upper || v > target
    product = product || n / scale != v
  }
  product && lower && upper
}

///|
// The target may be present in a pooled reference table. It cannot be
// the independent witness for the grid used to interpret its own bound.
fn complete_reference_grid(
  readings : Array[Double],
  target : Double,
  step : Double,
) -> Bool {
  let scale = (1.0 / step).round()
  let count = (target / step).round()
  let literal = count / scale
  // The other spelling of the bound is not a third endpoint. Keep
  // its exact gap but do not let it veto the two product witnesses.
  let paired = count * step == target &&
    literal != target &&
    readings.contains(literal) &&
    bracketing_ticks(readings, target, scale, step)
  if !paired && !readings.contains(step) {
    return false
  }
  let mut product = false
  for v in readings {
    if v == target || (paired && v == literal) {
      continue
    }
    let n = (v * scale).round()
    if n > 1.0e6 || n * step != v {
      return false
    }
    product = product || n / scale != v
  }
  product
}

///|
// For a literal target a competing observation can disqualify an
// inactive product as evidence for its tick. A dominated neighbor has
// no such vote. Keep actual coefficients distinct in both cases.
fn competing_neighbor(
  j : Int32,
  columns : Array[MeasurementColumn],
  face : Array[Int32],
  i : Int32,
  product : Double,
  input : Bool,
) -> Bool {
  let col = columns[j]
  if !col.frontier.contains(col.readings[i]) {
    return false
  }
  for r in face {
    if col.readings[r] != product {
      continue
    }
    let mut strict = false
    let mut worse = false
    fn compare(a : Double, b : Double, minimize : Bool) -> Unit {
      if a != b {
        if (a < b) == minimize {
          strict = true
        } else {
          worse = true
        }
      }
    }
    for k, v in col.opposite[r] {
      compare(v, col.opposite[i][k], !input)
    }
    for k, c in columns {
      if k != j {
        compare(c.readings[r], c.readings[i], input)
      }
    }
    if strict && !worse {
      return false
    }
  }
  true
}

///|
// On a complete grid selection does not invalidate the observed unit.
// On a mixed face, anchoring every tick to a multiplication-only target
// can move an unrelated decimal bound. Require evidence on BOTH sides of
// that target, not just an unrelated unit and a single matching peer.
fn supports_ticks(
  j : Int32,
  row : Array[Double],
  columns : Array[MeasurementColumn],
  face : Array[Int32],
  step : Double,
  input : Bool,
  at? : Double,
) -> Bool {
  let target = at.unwrap_or(row[j])
  let readings = columns[j].readings
  let nt = (target / step).round()
  let mut uniform = true
  let scale = (1.0 / step).round()
  let literal_target = nt / scale == target
  let evidence : Map[Int32, Bool] = Map([])
  let mut lower = false
  let mut upper = false
  for i in face {
    let x = readings[i]
    let n = (x / step).round()
    if n > 1.0e6 || n * step != x {
      uniform = false
      // For a product-only target do not decide by proximity or the
      // cost of a single peer. tick_mixture checks the entire literal
      // feasible cone, including neighbors several ulps away.
      if literal_target && n >= 1.0 && n <= 1.0e6 && n != nt {
        let gap = x.reinterpret_as_int64() - (n * step).reinterpret_as_int64()
        if (gap == 1L || gap == -1L) &&
          !columns[j].frontier.contains(n * step) &&
          competing_neighbor(j, columns, face, i, n * step, input) {
          evidence[n.to_int()] = false
        }
      }
    } else if x != target {
      if literal_target && !evidence.contains(n.to_int()) {
        evidence[n.to_int()] = true
      }
      if x < target {
        lower = true
      } else {
        upper = true
      }
    }
  }
  if uniform {
    return true
  }
  if nt > 1.0e6 || nt * step != target {
    return false
  }
  if literal_target {
    let mut count = 0
    for _, matched in evidence {
      if matched {
        count = count + 1
      }
    }
    return count >= 2
  }
  // Only check that the tick is bracketed here. Interpolation against
  // the other coordinates belongs to tick_mixture, after *all* units
  // have been inferred. A preliminary per-axis slope check would read
  // a second partial grid as literal and could veto a valid mixture.
  lower && upper
}

///|
fn displaced_section(lo : Double, hi : Double, input : Bool) -> Bool {
  let center = (lo + hi) / 2.0
  precise(lo).add(precise(hi)).compare(precise(center).mul(precise(2.0))) == 0 &&
  decimal_section(lo, center, hi, input)
}

///|
// Resolve conflicting decimal and binary interpolations using only
// the two endpoints and the bound. An unrelated row changing cost,
// quality or frontier membership cannot certify a different unit.
fn decimal_section(
  lo : Double,
  bound : Double,
  hi : Double,
  input : Bool,
) -> Bool {
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    let a = (lo * scale).round()
    let n = (bound * scale).round()
    let b = (hi * scale).round()
    if b > 1.0e6 {
      return false
    }
    if a <= 1.0 || a >= n || b <= n {
      continue
    }
    fn offset(x : Double, count : Double) -> Int64 {
      x.reinterpret_as_int64() - (count / scale).reinterpret_as_int64()
    }
    let x = offset(lo, a)
    let y = offset(bound, n)
    let z = offset(hi, b)
    fn exact_share() -> Bool {
      precise(bound)
      .sub(precise(lo))
      .mul(precise(b - n))
      .compare(precise(hi).sub(precise(bound)).mul(precise(n - a))) ==
      0
    }
    fn finer_products(center : Double) -> Bool {
      for q = scale * 10.0
          q <= 1.0e9 && (hi * q).round() <= 1.0e6
          q = q * 10.0 {
        if [lo, center, hi].all(fn(v) { (v * q).round() * (1.0 / q) == v }) {
          return true
        }
      }
      false
    }
    // A whole measurement unit also anchors its fractional readings.
    // A coherent product spelling of both fractions and their unit
    // must survive on either side of the nominal bound, regardless
    // of which additional reference readings are present.
    if x != 0L && x == y && y == z && n > 1.0 {
      let mut unit = n.to_int()
      while unit % 10 == 0 {
        unit = unit / 10
      }
      // The stricter decimal tick may already be a complete product
      // interpolation. Relaxing to its exact binary share cannot
      // invalidate it. A grid fitted only to the displaced limit is
      // not a witness for the stricter tick.
      if (if input { y == 1L } else { y == -1L }) &&
        primitive_spacing(n.to_int(), [a.to_int(), b.to_int()]) &&
        a * (1.0 / scale) != lo &&
        b * (1.0 / scale) != hi &&
        finer_products(n / scale) &&
        exact_share() {
        return false
      }
      if unit == 1 && finer_products(bound) {
        return false
      }
    }
    if x < -1L || x > 1L || y < -1L || y > 1L || z < -1L || z > 1L {
      continue
    }
    let step = 1.0 / scale
    let left = a * step == lo
    let right = b * step == hi
    // Require independent spacing, not a subdivision fitted to a
    // coarser product series. Two matching products at the endpoints
    // already explain the interval. With a literal target require a
    // matching product there and at one of two oppositely displaced
    // endpoints. Same-side shifts do not corroborate a literal midpoint.
    // When an off-product endpoint improves from the exact decimal
    // tick and the previous binary mixture is exact, that mixture
    // is still attainable. Do not infer an epsilon for the new input.
    let improved = (if left { z < 0L } else { x < 0L }) == input
    if y == 0L && x == -z && x != 0L && left != right && improved {
      let lower = precise(if left { lo } else { a / scale })
      let upper = precise(if right { hi } else { b / scale })
      let center = precise(bound)
      if center
        .sub(lower)
        .mul(precise(b - n))
        .compare(upper.sub(center).mul(precise(n - a))) ==
        0 {
        return false
      }
    }
    // Nonprimitive counts cannot establish a unique coarse spacing.
    // With a plain endpoint, accept a finer product interpretation only
    // if all readings fit and the exact binary share is the same as the
    // count share. This certificate does not depend on a second budget.
    if y != 0L &&
      (x == 0L || z == 0L) &&
      !primitive_spacing(n.to_int(), [a.to_int(), b.to_int()]) &&
      exact_share() &&
      finer_products(bound) {
      return false
    }
    return dyadic_spacing(a.to_int(), b.to_int(), n.to_int()) &&
      !(left && right) &&
      (if y != 0L {
        x != 0L || z != 0L
      } else {
        x != 0L && x == -z && n * step == bound && (left || right)
      })
  }
  false
}

///|
// The intersection can move past a feasible integer share when a
// reference improves. Recover its last bounded convergent, checking
// the favorable side by exact comparison (not an epsilon test).
fn supported_share(x : Precise, input : Bool) -> Precise? {
  let mut a = x.numerator
  let mut b = x.denominator
  let mut p0 = @bigint.BigInt::from_int(0)
  let mut p1 = @bigint.BigInt::from_int(1)
  let mut q0 = p1
  let mut q1 = p0
  while !b.is_zero() {
    let term = a / b
    let q = term * q1 + q0
    if q.compare_int(1000000) > 0 {
      break
    }
    let p = term * p1 + p0
    p0 = p1
    p1 = p
    q0 = q1
    q1 = q
    let rest = a % b
    a = b
    b = rest
  }
  if p1.is_zero() || p1.compare(q1) == 0 {
    return None
  }
  let w : Precise = { numerator: p1, denominator: q1, }
  if (if input { w.compare(x) <= 0 } else { w.compare(x) >= 0 }) {
    Some(w)
  } else {
    None
  }
}

///|
priv enum SectionGrid {
  Spelled
  Partial
  Unmarked
}

///|
// Inspect only the first supported decimal unit with an endpoint
// at, or adjacent to, a tick. A finer spelling cannot establish an
// independent unit. No comparison here relaxes a model constraint.
fn section_grid(lo : Double, bound : Double, hi : Double) -> SectionGrid {
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    let a = (lo * scale).round()
    let b = (hi * scale).round()
    if b > 1.0e6 {
      break
    }
    if a < 1.0 {
      continue
    }
    let step = 1.0 / scale
    if [lo, bound, hi].all(fn(x) {
        let k = (x * scale).round()
        k / scale == x || k * step == x
      }) {
      return Spelled
    }
    if [lo, hi].any(fn(x) {
        let gap = x.reinterpret_as_int64() -
          ((x * scale).round() / scale).reinterpret_as_int64()
        gap >= -1L && gap <= 1L
      }) {
      return Partial
    }
  }
  Unmarked
}

///|
// A binary unit conversion can leave the endpoints and target exactly
// collinear even though their shortest decimal spellings are not. An
// exact small integer ratio of the two gaps is independent evidence.
// Otherwise distinguish fully spelled, partial and unmarked sections.
// Keep the two endpoints and the exact share together. Certifying
// one tradeoff does not justify repricing either endpoint on its own.
fn binary_section(
  bound : Double,
  rule : ColumnRule,
  refs : MeasurementColumn,
  input : Bool,
) -> Array[(Double, Double, Precise)] {
  let aligned = []
  // For a relaxed copy, evaluate the same coordinate as for the
  // corresponding equal-budget copy. Conversion back to the destination
  // may have rounded the exact binary interpolation away.
  if rule is Converted(ratio, _, source, inner, _) {
    let v = ratio.source(bound)
    if ratio.destination(v) != bound {
      return aligned
    }
    let corrections = binary_section(v, inner, source, input)
    for (lo, hi, share) in corrections {
      let a = ratio.destination(lo)
      let b = ratio.destination(hi)
      if ratio.source(a) == lo && ratio.source(b) == hi {
        aligned.push((a, b, share))
      }
    }
    return aligned
  }
  let seen : Map[Int64, Bool] = Map([])
  let values = refs.frontier.filter(fn(v) {
    let key = v.reinterpret_as_int64()
    if seen.contains(key) {
      return false
    }
    seen[key] = true
    true
  })
  let lows = values.filter(fn(v) { v < bound })
  let highs = values.filter(fn(v) { v > bound })
  if lows.is_empty() ||
    highs.is_empty() ||
    (bound == bound.round() && refs.frontier.all(fn(v) { v == v.round() })) {
    return aligned
  }
  // A new point between a witness and the target need not participate
  // in the optimum. Check every bracketing pair, not only the nearest.
  let t = precise(bound)
  let limit = rule.bound(bound)
  let upper = highs.map(fn(h) { precise(h).sub(t) })
  for lo in lows {
    let lower = t.sub(precise(lo))
    for i, hi in highs {
      let cross = lower.div(lower.add(upper[i]))
      let share = if cross.denominator.compare_int(1000000) <= 0 {
        cross
      } else {
        match section_grid(lo, bound, hi) {
          Spelled => {
            // A strict improvement of a peer cannot invalidate a
            // certified binary share. Check the exact favorable side,
            // not a fixed number of representable steps from the peer.
            if !(rule is Literal) ||
              raw_reading(bound, adjacent=false) ||
              raw_reading(lo, adjacent=false) == raw_reading(hi, adjacent=false) {
              continue
            }
            let w = match supported_share(cross, input) {
              Some(v) => v
              None => continue
            }
            // Reconstruct the off-grid endpoint at equality. It must
            // itself be representable: moving the *plain* endpoint or
            // rounding a fractional ulp would invent a binary witness.
            let other = precise(1.0).sub(w)
            let endpoint = if raw_reading(lo, adjacent=false) {
              t.sub(w.mul(precise(hi))).div(other)
            } else {
              t.sub(other.mul(precise(lo))).div(w)
            }
            if precise(endpoint.value()).compare(endpoint) != 0 {
              continue
            }
            w
          }
          // A nearby binary intersection cannot certify a different
          // share when both endpoints are already exact readings of
          // the selected product grid. Keep the strict side strict.
          Partial if rule is Measured(step, _) &&
            (lo / step).round() * step == lo &&
            (hi / step).round() * step == hi => continue
          Partial =>
            match supported_share(cross, input) {
              Some(v) => v
              None => continue
            }
          // Without a decimal anchor, use the exact binary cut. Every
          // convex combination tight on this coordinate decomposes
          // into edge intersections and peers already on the bound,
          // even if the final weights are simple but the cuts are not.
          Unmarked => cross
        }
      }
      if decimal_section(lo, bound, hi, input) {
        continue
      }
      let left = rule.peer(lo, refs, input)
      let right = rule.peer(hi, refs, input)
      let gap = left.add(right.sub(left).mul(share)).compare(limit)
      if (if input { gap > 0 } else { gap < 0 }) {
        aligned.push((lo, hi, share))
      }
    }
  }
  aligned
}

///|
fn binary_ratio(rule : ColumnRule, x : Double, target : Double) -> Precise {
  if rule is Converted(ratio, _, _, _, _) {
    let v = ratio.source(x)
    if ratio.destination(v) != x {
      return decimal_measurement(x).div(decimal_measurement(target))
    }
    return precise(v).div(precise(ratio.source(target)))
  }
  precise(x).div(precise(target))
}

///|
priv struct ReadingScope {
  hidden_only : Bool
  exclude_local : Bool
  local_pairs : Array[(Double, Double, Precise)]
}

///|
priv enum Section {
  Original
  ExactRatio
  Alternative(ReadingScope)
  Interpolated(Array[(Double, Double, Precise)])
}

///|
// A lossless power-of-two unit change only shifts the binary
// exponent. At each supported decimal unit, test the largest such
// shift below the tick limit. All coarser counts double exactly.
fn raw_reading(x : Double, adjacent~ : Bool = true) -> Bool {
  let mut v = x
  for scale = 1.0; scale <= 1.0e9; scale = scale * 10.0 {
    while v * scale > 1.0e6 {
      v = v / 2.0
    }
    while v * scale <= 5.0e5 {
      v = v * 2.0
    }
    let tick = (v * scale).round() / scale
    let delta = tick.reinterpret_as_int64() - v.reinterpret_as_int64()
    if delta == 0L || (adjacent && delta >= -1L && delta <= 1L) {
      return false
    }
  }
  true
}

///|
// An uncalibrated reading can describe either the binary value or
// its round-tripping decimal spelling. Never discard one interpretation
// simply because an unrelated reference was added to this column.
fn unstructured_column(
  rule : ColumnRule,
  refs : MeasurementColumn,
  bound : Double,
  joint : Bool,
) -> Bool {
  if rule is Converted(ratio, _, source, inner, _) {
    // A binary alternative divides by the source limit. If the inverse
    // skipped this reading, that would substitute a neighboring limit
    // for the actual one. Keep the gap in the destination coordinates,
    // just as for pairwise binary sections.
    let v = ratio.source(bound)
    return ratio.destination(v) == bound &&
      unstructured_column(inner, source, v, joint)
  }
  let literal = rule is Literal
  if (!literal && !joint) ||
    !refs.frontier.any(fn(v) { v < bound }) ||
    !refs.frontier.any(fn(v) { v > bound }) {
    return false
  }
  if literal && raw_reading(bound) {
    return true
  }
  let plain = !raw_reading(bound, adjacent=false)
  let low = []
  let high = []
  let mut lower = false
  let mut higher = false
  let mut first = 0.0
  let mut anchored = false
  // Count the distinct off-bound observations, not just the plain
  // ticks: two or more endpoints may be displaced at the same time.
  let distinct = []
  for v in refs.frontier {
    if v == bound {
      continue
    }
    if distinct.length() < 3 && !distinct.contains(v) {
      distinct.push(v)
    }
    if raw_reading(v) {
      if literal && (plain || (first != 0.0 && first != v)) {
        return true
      }
      first = v
    } else if raw_reading(v, adjacent=false) {
      if v < bound {
        lower = true
      } else {
        higher = true
      }
    } else {
      let side = if v < bound { low } else { high }
      if side.length() < 3 && !side.contains(v) {
        side.push(v)
      }
      let n = (bound / v).round()
      // One observed step with a product equal to the bound is only a
      // marker. Require a second observed tick above the bound before
      // it can displace an interpretation supported by joint margins.
      if n >= 2.0 &&
        n <= 1.0e6 &&
        n * v == bound &&
        refs.frontier.any(fn(other) {
          if other <= bound {
            return false
          }
          let count = (other / v).round()
          count <= 1.0e6 && count * v == other
        }) {
        anchored = true
      }
    }
  }
  if literal &&
    plain &&
    ((lower && high.length() >= 2) || (higher && low.length() >= 2)) {
    return true
  }
  // A spare peer at (say) half a plain target is not a measurement
  // witness. For an adjacent target, require an exact unit product
  // before preferring a two-tick interpolation over a joint reading.
  let ticks = low.length() + high.length()
  joint &&
  (plain || !anchored || ticks >= 3) &&
  distinct.length() >= 3 &&
  (first != 0.0 || lower || higher || (!plain && ticks >= 3))
}

///|
// A solution on two independent margins need not lie on any one
// calibrated pair. Ignore fixed coordinates and separate pairwise
// trades with no common off-bound observations.
fn joint_tradeoff(
  j : Int32,
  values : Array[Double],
  refs : Array[MeasurementColumn],
  copies : Array[Array[Bool]],
  relaxed_input? : Bool,
) -> Bool {
  if values.length() < 3 {
    return false
  }
  // All frontier columns use the same active peer indices.
  let margins : Array[Int32] = []
  for k, col in refs {
    if copies[j][k] {
      continue
    }
    let below = col.frontier.any(fn(x) { x < values[k] })
    let above = col.frontier.any(fn(x) { x > values[k] })
    if !below || !above {
      // An independent varying allowance can become entirely slack.
      // Do not withdraw an existing reading at that last endpoint.
      // A tight extreme, in contrast, can exclude all varying peers.
      guard relaxed_input is Some(input) else { continue }
      if !(if input { below } else { above }) ||
        col.frontier.all(fn(x) { x == col.frontier[0] }) {
        continue
      }
    }
    for m in margins {
      if !copies[k][m] {
        for i, v in col.frontier {
          if v != values[k] && refs[m].frontier[i] != values[m] {
            return true
          }
        }
      }
    }
    margins.push(k)
  }
  false
}

///|
// Side-only dominance can hide an entire plan needed to meet the
// opposite coordinates. Only consider globally undominated readings.
// If this side already brackets the target, an isolated extra reading
// is not evidence: the hidden observations must independently bracket
// it. In either case, do not count hidden markers as extra tick votes.
fn raw_bracket(
  col : MeasurementColumn,
  active : Array[Array[Double]],
  j : Int32,
  target : Double,
) -> Bool {
  if col.frontier.length() == col.readings.length() {
    return false
  }
  let crosses = col.frontier.any(fn(v) { v < target }) &&
    col.frontier.any(fn(v) { v > target })
  let values = active.map(fn(row) { row[j] })
  let candidates = if crosses {
    values.filter(fn(v) { !col.frontier.contains(v) })
  } else {
    values
  }
  if !candidates.any(fn(v) { v < target }) ||
    !candidates.any(fn(v) { v > target }) {
    return false
  }
  if raw_reading(target) {
    return true
  }
  let mut first = 0.0
  for v in candidates {
    if v != target && raw_reading(v) {
      if !raw_reading(target, adjacent=false) || (first != 0.0 && first != v) {
        return true
      }
      first = v
    }
  }
  false
}

///|
fn below_one_tick(low : Double, high : Double) -> Bool {
  let h = precise(high)
  h.sub(precise(low)).mul(precise(1.0e6)).compare(h) < 0
}

///|
// A small rational share of a few consecutive floating-point steps is
// not a unit witness. If even the endpoints cannot be distinct counts
// on any supported grid, use one decimal coordinate for the entire
// local interval. Choosing the more favorable spelling at each target
// separately can bend a straight VRS edge. Check the bracketing peers,
// not just the column range: unused remote peers cannot widen this edge.
fn sub_tick_bracket(
  active : Array[Array[Double]],
  j : Int32,
  target : Double,
) -> Bool {
  let mut low = 0.0
  let mut high = 0.0
  for row in active {
    let x = row[j]
    if x < target && x > low {
      low = x
    } else if x > target && (high == 0.0 || x < high) {
      high = x
    }
  }
  low > 0.0 && high > 0.0 && below_one_tick(low, high)
}

///|
// When an endpoint improves across the grid boundary, every plan at
// the previous, wider interval is still attainable. Price that pair at
// the nearest representable *worse* endpoint spanning one full tick.
// This never uses a short binary share from the narrow interval itself.
fn wider_section(
  lo : Double,
  target : Double,
  hi : Double,
  input : Bool,
) -> Precise? {
  let low = precise(lo)
  let high = precise(hi)
  let limit = precise(target)
  let ratio = precise(999999.0).div(precise(1.0e6))
  let edge = if input { low.div(ratio) } else { high.mul(ratio) }
  let rounded = edge.value()
  let outward = if (if input {
      precise(rounded).compare(edge) < 0
    } else {
      precise(rounded).compare(edge) > 0
    }) {
    (rounded.reinterpret_as_int64() + (if input { 1L } else { -1L })).reinterpret_as_double()
  } else {
    rounded
  }
  let a = if input { low } else { precise(outward) }
  let b = if input { precise(outward) } else { high }
  let w = limit.sub(a).div(b.sub(a))
  let left = decimal_measurement(lo)
  let gap = left
    .add(decimal_measurement(hi).sub(left).mul(w))
    .compare(decimal_measurement(target))
  if (if input { gap > 0 } else { gap < 0 }) {
    Some(w)
  } else {
    None
  }
}

///|
// A literal decimal price does not cease to be a literal when its
// integer count exceeds the inference limit for multiplication grids.
// Require an exact round trip on a common supported decimal scale,
// with the minor units still separately representable in binary64.
fn literal_counts(target : Double, readings : Array[Double]) -> Bool {
  for scale = 1.0; scale <= 1.0e9; scale = scale * 10.0 {
    fn tick(v : Double) -> Bool {
      let count = (v * scale).round()
      count < 4503599627370496.0 && count / scale == v
    }
    // Reference prices are observations, the limit is not. An off-grid
    // target between two literal prices need not itself be a count:
    // allowing it to reprice just this axis can invent a joint trade.
    if readings.all(tick) &&
      (
        tick(target) ||
        (
          readings.any(fn(x) { x < target }) &&
          readings.any(fn(x) { x > target })
        )
      ) {
      return true
    }
  }
  // A shared binary subdivision may move literal ticks below 10^-9.
  // Undo only an exact exponent shift, with all counts in range and
  // with every original decimal ratio preserved, not just the Doubles.
  let mut largest = target
  for v in readings {
    largest = largest.max(v)
  }
  let mut scale = 1.0e9
  while largest * scale <= 5.0e5 {
    scale = scale * 2.0
  }
  fn shifted_tick(v : Double) -> Bool {
    let count = (v * scale).round()
    count / scale == v &&
    decimal_measurement(v).mul(precise(scale)).compare(precise(count)) == 0
  }
  scale > 1.0e9 && shifted_tick(target) && readings.all(shifted_tick)
}

///|
fn binary_sections(
  values : Array[Double],
  refs : Array[MeasurementColumn],
  rules : Array[ColumnRule],
  active : Array[Array[Double]],
  copies : Array[Array[Bool]],
  face : Array[Int32],
  input : Bool,
) -> Array[Section] {
  values.mapi(fn(j, target) {
    // A peer forced to zero by another extreme cannot make a literal
    // bracket ambiguous. Keep all peers in the optimization itself.
    fn priced_face() -> Bool {
      if face.length() < 2 || face.length() == refs[j].readings.length() {
        return false
      }
      let readings = face.map(fn(i) { refs[j].readings[i] })
      readings.any(fn(x) { x < target }) &&
      readings.any(fn(x) { x > target }) &&
      literal_counts(target, readings)
    }
    if rules[j] is Literal &&
      (literal_counts(target, active.map(fn(row) { row[j] })) || priced_face()) {
      // Exact small shares are separate evidence for a particular
      // pair. A long binary quotient, by contrast, cannot overrule a
      // column of literal decimal counts merely because they are large.
      let pairs = []
      for (lo, hi, share) in binary_section(target, rules[j], refs[j], input) {
        if below_one_tick(lo, hi) {
          if wider_section(lo, target, hi, input) is Some(w) {
            pairs.push((lo, hi, w))
          }
        } else if share.denominator.compare_int(1000000) <= 0 {
          pairs.push((lo, hi, share))
        }
      }
      return if pairs.is_empty() { Original } else { Interpolated(pairs) }
    }
    // A complete multiplication scale is already a single exact
    // coordinate system. Other crossing margins cannot turn its ticks
    // back into literals or supply a competing binary intersection.
    if rules[j] is Measured(step, _) {
      fn tick(v : Double) -> Bool {
        let count = (v / step).round()
        count <= 1.0e6 && count * step == v
      }
      if tick(target) && refs[j].frontier.all(tick) {
        // The visible grid only certifies its own observations. An
        // independently bracketed hidden plan still has its raw reading.
        if raw_bracket(refs[j], active, j, target) &&
          active.any(fn(row) { !tick(row[j]) }) {
          return Alternative({
            hidden_only: true,
            exclude_local: false,
            local_pairs: [],
          })
        }
        return Original
      }
    }
    let col = refs[j]
    let exclude_local = (rules[j] is Literal || rules[j] is Deferred) &&
      sub_tick_bracket(active, j, target)
    // A nearby pair fixes its own decimal edge, not the reading of a
    // separate, wider plan on this axis. Keep the latter available but
    // never use its alternate prices for the local observations.
    let local_pairs = []
    if exclude_local {
      let separate = active.any(fn(row) {
          row[j] < target && !below_one_tick(row[j], target)
        }) &&
        active.any(fn(row) {
          row[j] > target && !below_one_tick(target, row[j])
        })
      for (lo, hi, share) in binary_section(target, rules[j], col, input) {
        if below_one_tick(lo, hi) {
          if wider_section(lo, target, hi, input) is Some(w) {
            local_pairs.push((lo, hi, w))
          }
        } else if below_one_tick(lo, target) || below_one_tick(target, hi) {
          local_pairs.push((lo, hi, share))
        }
      }
      if !separate {
        return if local_pairs.is_empty() {
          Original
        } else {
          Interpolated(local_pairs)
        }
      }
    }
    let joint = joint_tradeoff(j, values, refs, copies, relaxed_input=input)
    if unstructured_column(rules[j], col, target, joint) {
      return Alternative({ hidden_only: false, exclude_local, local_pairs, })
    }
    // A hidden bracket consisting only of blocked observations has no
    // alternative to certify. In particular it must not replace an
    // existing visible pair with an unusable hidden-only reading.
    if rules[j] is Literal &&
      raw_bracket(col, active, j, target) &&
      (
        !exclude_local ||
        raw_bracket(
          col,
          active.filter(fn(row) {
            row[j] == target ||
            !below_one_tick(row[j].min(target), row[j].max(target))
          }),
          j,
          target,
        )
      ) {
      // Hidden observations can certify their own plan, not change
      // the interpretation of an already bracketed frontier.
      if col.frontier.any(fn(v) { v < target }) &&
        col.frontier.any(fn(v) { v > target }) {
        return Alternative({ hidden_only: true, exclude_local, local_pairs, })
      }
      return Alternative({ hidden_only: false, exclude_local, local_pairs, })
    }
    let all = binary_section(target, rules[j], refs[j], input)
    let corrections = if exclude_local {
      local_pairs +
      all.filter(fn(pair) {
        !below_one_tick(pair.0, target) && !below_one_tick(target, pair.1)
      })
    } else {
      all
    }
    if corrections.is_empty() {
      Original
    } else if !exclude_local &&
      refs[j].frontier.all(fn(x) {
        binary_ratio(rules[j], x, target).denominator.compare_int(1000000) <= 0
      }) {
      ExactRatio
    } else {
      Interpolated(corrections)
    }
  })
}

///|
// A selection can make a previously dominated row usable. Such a row
// may not follow the exact proportionality of the original frontier.
// Keep its own measurement rather than synthesizing it from another axis.
fn follows_axis(
  row : Array[Double],
  peer : Array[Double],
  k : Int32,
  base : Int32,
) -> Bool {
  k == base || same_ray(row[k], row[base], [peer[k]], [peer[base]], true)
}

///|
fn normalize_columns(
  row : Array[Double],
  peers : Array[Array[Double]],
  maxima : Array[Double],
  rules : Array[(ColumnRule, Int32, Int32, Section)],
  reference : Array[MeasurementColumn],
  input : Bool,
  alternatives : Array[(Int32, Array[Precise])],
  blocked : Map[Int32, Array[Bool]],
  offset : Int32,
) -> (Array[Precise], Array[Array[Precise]]) {
  let target = []
  let matrix : Array[Array[Precise]] = Array::makei(peers.length(), fn(_) { [] })
  for j, high in maxima {
    let divisor = precise(binary_scale(high))
    let (rule, k, base, binary) = rules[j]
    if !(binary is Original) {
      let scale = decimal_measurement(row[base]).div(divisor)
      target.push(decimal_measurement(row[j]).div(divisor))
      if binary is Alternative(scope) {
        if scope.hidden_only || scope.exclude_local {
          blocked[offset + j] = peers.map(fn(peer) {
            if scope.exclude_local &&
              peer[k] != row[k] &&
              below_one_tick(peer[k].min(row[k]), peer[k].max(row[k])) {
              return true
            }
            if !scope.hidden_only {
              return false
            }
            for t, v in reference[k].frontier {
              if peer[k] == v {
                let same = for h, col in reference {
                  if peer[h] != col.frontier[t] {
                    break false
                  }
                } nobreak {
                  true
                }
                if same {
                  return true
                }
              }
            }
            false
          })
        }
        let other = peers.map(fn(peer) {
          let value = if follows_axis(row, peer, k, base) {
            binary_ratio(rule, peer[k], row[k]).mul(scale)
          } else {
            decimal_measurement(peer[j]).div(divisor)
          }
          if input {
            value
          } else {
            value.neg()
          }
        })
        alternatives.push((offset + j, other))
      }
      // Apply the numerical divisor only AFTER interpreting each
      // observation. Re-decimalizing peer / divisor would create a
      // third reading, even when both supplied representations reject
      // the plan. A real shared rescale already uses the base panel.
      let limit = rule.bound(row[k])
      for i, peer in peers {
        if !follows_axis(row, peer, k, base) {
          matrix[i].push(decimal_measurement(peer[j]).div(divisor))
          continue
        }
        let x = peer[k]
        let ratio = if binary is ExactRatio {
          binary_ratio(rule, x, row[k])
        } else {
          rule.peer(x, reference[k], input).div(limit)
        }
        matrix[i].push(ratio.mul(scale))
      }
      continue
    }
    // Keep every LP dimension (including distinct direction components)
    // but express an exact change of units in the representative's grid.
    if k != base {
      let ratio = decimal_measurement(row[base]).div(
        decimal_measurement(row[k]),
      )
      let scale = ratio.div(divisor)
      if row[j] == row[base] {
        target.push(rule.bound(row[k]).mul(scale))
      } else {
        target.push(decimal_measurement(row[j]).div(divisor))
      }
      for i, peer in peers {
        matrix[i].push(
          if follows_axis(row, peer, k, base) {
            rule.peer(peer[k], reference[k], input).mul(scale)
          } else {
            decimal_measurement(peer[j]).div(divisor)
          },
        )
      }
    } else {
      target.push(rule.bound(row[j]).div(divisor))
      for i, peer in peers {
        let value = rule.peer(peer[j], reference[j], input)
        matrix[i].push(value.div(divisor))
      }
    }
  }
  (target, matrix)
}

///|
// Certify the combination, not either endpoint. All other coordinates
// stay on the original segment. A shared pair may be oriented oppositely
// on another axis; combine its certificates at identical exact shares.
fn add_sections(
  row : Array[Double],
  peers : Array[Array[Double]],
  maxima : Array[Double],
  rules : Array[(ColumnRule, Int32, Int32, Section)],
  matrix : Array[Array[Precise]],
  offset : Int32,
  pairs : Map[Int32, Array[Mixture]],
  mixtures : Array[Mixture],
) -> Unit {
  for j, (_, k, base, section) in rules {
    let sections = match section {
      Interpolated(pairs) => pairs
      // A local pair uses a blocked peer, so its correction applies
      // only to the original row, never on the other interpretation.
      Alternative(scope) if !scope.local_pairs.is_empty() => scope.local_pairs
      _ => continue
    }
    let limit = decimal_measurement(row[base]).div(
      precise(binary_scale(maxima[j])),
    )
    for (lo, hi, share) in sections {
      for l, left in peers {
        if left[k] != lo || !follows_axis(row, left, k, base) {
          continue
        }
        for h, right in peers {
          if right[k] != hi || !follows_axis(row, right, k, base) {
            continue
          }
          let (a, b, w) = if l < h {
            (l, h, share)
          } else {
            (h, l, precise(1.0).sub(share))
          }
          let key = a * peers.length() + b
          let group = pairs.get_or_default(key, [])
          let mix = for item in group {
            if item.w.compare(w) == 0 {
              break item
            }
          } nobreak {
            let item : Mixture = { a, b, w, corrections: [], }
            group.push(item)
            pairs[key] = group
            mixtures.push(item)
            item
          }
          let gap = matrix[a][j]
            .add(matrix[b][j].sub(matrix[a][j]).mul(w))
            .sub(limit)
          // The LP has -Y in output rows; both corrections are reductions.
          mix.corrections.push((offset + j, gap.abs()))
        }
      }
    }
  }
}

///|
// With sum(lambda) >= 1, a fixed input at the peer minimum forces
// every higher-input weight to zero. Dually, a fixed output at the
// maximum works with sum(lambda) <= 1. These are bounds of the
// no-worse-than-target set, not restrictions on the actual radial LP.
fn restrict_face(
  indices : Array[Int32],
  columns : Array[MeasurementColumn],
  target : Array[Double],
  input : Bool,
) -> Array[Int32] {
  let mut active = indices
  for j, v in target {
    if active.any(fn(i) {
        if input {
          columns[j].readings[i] < v
        } else {
          columns[j].readings[i] > v
        }
      }) {
      continue
    }
    let tight = active.filter(fn(i) { columns[j].readings[i] == v })
    // Inconsistent extrema have no shared face. Never retain the first
    // one encountered: doing so makes a column permutation observable.
    if tight.is_empty() {
      return []
    }
    active = tight
  }
  active
}

///|
fn scale_panel(
  data : Dataset,
  unit : Int32,
  reference : Dataset,
  budget : Int32,
  direction? : (Array[Double], Array[Double]),
) -> Result[ScaledPanel, DeaError] {
  match compatible(data, reference) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if unit < 0 || unit >= data.size() {
    return Err(Invalid("evaluation row index outside dataset"))
  }
  if budget < 0 || budget > 50000 {
    return Err(Invalid("internal model size or iteration budget invalid"))
  }
  let (dx, dy, rx, ry, eval_grid, ref_grid) = if data.same_conversion(reference) {
    (
      data.base_x,
      data.base_y,
      reference.base_x,
      reference.base_y,
      data.base_grid,
      reference.base_grid,
    )
  } else {
    let cx = data.units_x.mapi(fn(j, u) { u == reference.units_x[j] })
    let cy = data.units_y.mapi(fn(j, u) { u == reference.units_y[j] })
    (
      common_basis(data.base_x, data.xs, cx),
      common_basis(data.base_y, data.ys, cy),
      common_basis(reference.base_x, reference.xs, cx),
      common_basis(reference.base_y, reference.ys, cy),
      shared_grid(data, cx, cy),
      shared_grid(reference, cx, cy),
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
  for (high, low) in [(xscale, xmin), (yscale, ymin)] {
    for j in 0..<high.length() {
      if !spread_in_range(high[j] / low[j]) {
        return Err(Invalid("column dynamic range exceeds 1e6"))
      }
    }
  }
  if direction is Some((gx, gy)) {
    let relative_x0 = dx[unit].mapi(fn(j, v) { v / xscale[j] })
    let relative_y0 = dy[unit].mapi(fn(j, v) { v / yscale[j] })
    match validate_direction(gx, gy, relative_x0, relative_y0) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  }
  // Infer units on convex mixtures at the unchanged target, before
  // choosing an orientation or imposing returns to scale. A feasible
  // convex combination must still be feasible when the sum constraint
  // is relaxed; the coefficient matrix cannot depend on this choice.
  // This face supplies evidence only: the LP below still includes every
  // undominated peer, including those used by external / super scores.
  // Fix the interpretation of a unit before a reference selection. A
  // leave-one-out solution must remain feasible after padding its weights
  // with zero. Reprice a mixed column on a smaller set and that invariant
  // no longer holds. Only actual selected peers enter the final program.
  let indices = undominated(rx, ry)
  let peers_x = indices.map(fn(i) { rx[i] })
  let peers_y = indices.map(fn(i) { ry[i] })
  let (evidence_x, evidence_y) = if ref_grid.x[0].readings.length() ==
    rx.length() {
    (peers_x, peers_y)
  } else {
    fn readings(cols : Array[MeasurementColumn]) -> Array[Array[Double]] {
      Array::makei(cols[0].readings.length(), fn(i) {
        cols.map(fn(c) { c.readings[i] })
      })
    }
    let full_x = readings(ref_grid.x)
    let full_y = readings(ref_grid.y)
    let active = undominated(full_x, full_y)
    (active.map(fn(i) { full_x[i] }), active.map(fn(i) { full_y[i] }))
  }
  let (xr, yr, presolve) = match
    joint_rules(
      dx[unit],
      dy[unit],
      eval_grid,
      ref_grid,
      evidence_x,
      evidence_y,
      budget,
    ) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let alternatives = []
  let blocked = Map([])
  let (x0, x) = normalize_columns(
    dx[unit],
    peers_x,
    xscale,
    xr,
    ref_grid.x,
    true,
    alternatives,
    blocked,
    0,
  )
  let (y0, y) = normalize_columns(
    dy[unit],
    peers_y,
    yscale,
    yr,
    ref_grid.y,
    false,
    alternatives,
    blocked,
    x0.length(),
  )
  let mixtures = []
  let pairs = Map([])
  add_sections(dx[unit], peers_x, xscale, xr, x, 0, pairs, mixtures)
  add_sections(dy[unit], peers_y, yscale, yr, y, x0.length(), pairs, mixtures)
  Ok({ presolve, indices, mixtures, alternatives, blocked, x, y, x0, y0, })
}

///|
// Signed peer-only limits at the evaluation point, independent of
// whether a radial factor or a directional improvement moves the RHS.
fn ScaledPanel::reading_limits(self : ScaledPanel) -> Array[Precise] {
  if self.alternatives.is_empty() {
    []
  } else {
    self.x0 + self.y0.map(fn(v) { v.neg() })
  }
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
// Only the LP imposes the requested bounds on sum(lambda).
fn intensity_bounds(returns : Returns) -> (Bool, Bool) {
  match returns {
    CRS => (false, false)
    VRS => (true, true)
    NIRS => (false, true)
    NDRS => (true, false)
  }
}

///|
fn returns_constraints(
  a : Array[Array[Precise]],
  b : Array[Precise],
  columns : Int32,
  peers : Int32,
  returns : Returns,
) -> Unit {
  let (lower, upper) = intensity_bounds(returns)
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
  let p = match scale_panel(data, unit, reference, budget) {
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
  let sol = match
    solve_model(
      a,
      b,
      c,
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
  if (sol.objective - c[n] * sol.values[n]).abs() > 1.0e-7 {
    return Err(Numerical("objective mismatch"))
  }
  projection(
    data,
    unit,
    reference,
    p.peer_weights(sol.values, reference.size()),
    sol.values[n],
    sol.iterations + p.presolve,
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
