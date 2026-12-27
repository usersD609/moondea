///|
fn column_rule(
  j : Int32,
  row : Array[Double],
  evaluation : MeasurementColumn,
  reference : Array[MeasurementColumn],
  face : Array[Int32],
  input : Bool,
) -> ColumnRule {
  // A selected or dominated row can lie outside the original frontier's
  // grid. Such a unit says nothing about this target: use the same
  // evidence as for an independently constructed one-row evaluation.
  if evaluation.step is Some(step) {
    let n = (row[j] / step).round()
    // A frontier-only hint depends on the opposite side of the
    // evaluation panel. It cannot supply a missing reference unit.
    if n > 1.0e6 ||
      n * step != row[j] ||
      inactive_marker(reference[j], row[j], step) ||
      (
        !reference[j].readings.contains(step) &&
        row[j] != step &&
        !evaluation.readings.all(fn(v) { (v / step).round() * step == v })
      ) {
      return split_step(j, row, reference, face, input)
    }
  }
  match evaluation.step {
    Some(u) if supports_ticks(j, row, reference, face, u, input) =>
      Measured(u, tick_unit(row[j], u))
    Some(_) => Deferred
    None => split_step(j, row, reference, face, input)
  }
}

///|
fn ColumnRule::peer(
  self : ColumnRule,
  x : Double,
  reference : MeasurementColumn,
  input : Bool,
) -> Precise {
  match self {
    Measured(step, unit) => tick_measurement(x, step, unit)
    Interval(step, bound) =>
      if (x / step).round() == bound {
        decimal_measurement(x)
      } else {
        tick_measurement(x, step, decimal_measurement(step))
      }
    Mixed(scale) =>
      mixed_measurement(
        x,
        scale,
        reference.readings,
        input,
        frontier=reference.frontier,
      )
    Converted(ratio, factor, other, rule, target) =>
      // A copy of the evaluated coordinate has exactly zero gap.
      // The scale may be calibrated at a stricter bound on a different
      // axis. Even a reversible conversion need not preserve the gap
      // after tick calibration at that other bound.
      if x == target {
        decimal_measurement(target)
      } else if ratio.destination(ratio.source(x)) == x {
        rule.peer(ratio.source(x), other, input).mul(factor)
      } else {
        // A distinct, non-reversible observation stays on its own side
        // of the converted tick (in particular the evaluated row).
        decimal_measurement(x)
      }
    Literal | Deferred => decimal_measurement(x)
  }
}

///|
// The literal alternative to a partially calibrated conversion lives
// in the same source coordinates. Re-decimalizing the destination
// instead can lose an exact convex mixture when another limit loosens.
fn ColumnRule::uncalibrated(self : ColumnRule) -> ColumnRule {
  match self {
    Converted(ratio, factor, other, _, target) =>
      Converted(ratio, factor, other, Literal, target)
    _ => Literal
  }
}

///|
fn ColumnRule::bound(self : ColumnRule, target : Double) -> Precise {
  match self {
    Measured(step, unit) => tick_measurement(target, step, unit)
    _ => decimal_measurement(target)
  }
}

///|
// Keep the projection technology fixed across all evaluated rays.
fn joint_rules(
  x : Array[Double],
  y : Array[Double],
  evaluation : MeasurementGrid,
  reference : MeasurementGrid,
  rx : Array[Array[Double]],
  ry : Array[Array[Double]],
  budget : Int32,
) -> Result[
  (
    Array[(ColumnRule, Int32, Int32, Section)],
    Array[(ColumnRule, Int32, Int32, Section)],
    Int32,
  ),
  DeaError,
] {
  // Group on the original undominated panel, not on the selected LP
  // variables. Removing a non-proportional peer cannot retroactively
  // change the prices of the remaining rows.
  // A repeated observation column is one piece of measurement evidence,
  // not an independent restriction on its own interpolation. Keep the
  // original dimensions in the actual LP, especially for slack objectives
  // and directions whose components may differ on identical readings.
  let (xi, xmap, xt) = distinct_axes(x, evaluation.x, reference.x, rx, true)
  let (yi, ymap, yt) = distinct_axes(y, evaluation.y, reference.y, ry, false)
  fn reduce(
    rows : Array[Array[Double]],
    axes : Array[Int32],
  ) -> Array[Array[Double]] {
    if axes.length() == rows[0].length() {
      return rows
    }
    rows.map(fn(row) { axes.map(fn(j) { row[j] }) })
  }
  let xs = reduce(rx, xi)
  let ys = reduce(ry, yi)
  // A target row contributes zero to every gap. It cannot turn a
  // different allowance on a copy into a second measurement activity.
  // Check each pair directly: a binary and a decimal conversion cannot
  // be chained. This is for counting margins only, not merging LP rows.
  fn activity_copies(
    rows : Array[Array[Double]],
    bounds : Array[Double],
  ) -> Array[Array[Bool]] {
    let n = bounds.length()
    if n < 3 {
      return []
    }
    let peers = rows.filter(fn(row) { row != bounds })
    let columns = Array::makei(n, fn(j) { peers.map(fn(row) { row[j] }) })
    // Two columns can also spell exactly the same integer counts in
    // different observed units. Require all products, including both
    // distinct multiples above the unit, to reproduce without rounding
    // a neighboring observation onto the grid.
    fn counts(column : Array[Double]) -> Array[Double]? {
      if column.length() < 3 {
        return None
      }
      let mut unit = column[0]
      for v in column {
        unit = unit.min(v)
      }
      let ticks = []
      let mut first = 0.0
      let mut distinct = false
      for v in column {
        let count = (v / unit).round()
        if count > 1.0e6 || count * unit != v {
          return None
        }
        if count > 1.0 {
          distinct = distinct || (first != 0.0 && first != count)
          first = count
        }
        ticks.push(count)
      }
      if distinct {
        Some(ticks)
      } else {
        None
      }
    }
    let ticks = columns.map(counts)
    let copies = Array::makei(n, fn(_) { Array::make(n, false) })
    for j in 0..<n {
      copies[j][j] = true
      for k in 0..<j {
        let a = columns[j]
        let b = columns[k]
        if a == b ||
          (ticks[j] is Some(_) && ticks[j] == ticks[k]) ||
          same_ray(a[0], b[0], a, b, true) {
          copies[j][k] = true
          copies[k][j] = true
        }
      }
    }
    copies
  }
  let xbounds = xi.map(fn(j) { x[j] })
  let ybounds = yi.map(fn(j) { y[j] })
  let xcopies = activity_copies(xs, xbounds)
  let ycopies = activity_copies(ys, ybounds)
  let (xr, cx, xface) = match
    side_rules(
      xbounds,
      xi.map(fn(j) { evaluation.x[j] }),
      xi.map(fn(j) { reference.x[j] }),
      xs,
      xcopies,
      ybounds,
      ys,
      true,
      budget,
    ) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let (yr, cy, yface) = match
    side_rules(
      ybounds,
      yi.map(fn(j) { evaluation.y[j] }),
      yi.map(fn(j) { reference.y[j] }),
      ys,
      ycopies,
      xbounds,
      xs,
      false,
      budget - cx,
    ) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let bx = binary_sections(
    xbounds,
    xi.map(fn(j) { reference.x[j] }),
    xr,
    xs,
    xcopies,
    xface,
    true,
  )
  let by = binary_sections(
    ybounds,
    yi.map(fn(j) { reference.y[j] }),
    yr,
    ys,
    ycopies,
    yface,
    false,
  )
  Ok(
    (
      xmap.mapi(fn(i, j) { (xr[j], xi[j], xt[i], bx[j]) }),
      ymap.mapi(fn(i, j) { (yr[j], yi[j], yt[i], by[j]) }),
      cx + cy,
    ),
  )
}

///|
// Require exact cross products in one consistent representation. Decimal
// and binary proportionality are both possible after unit conversion.
fn same_ray(
  x : Double,
  y : Double,
  a : Array[Double],
  b : Array[Double],
  allow_binary : Bool,
) -> Bool {
  if a.length() != b.length() || a[0] == b[0] || x == y {
    return false
  }
  // Quickly exclude unrelated columns before constructing exact ratios.
  if (a[0] < b[0]) != (x < y) {
    return false
  }
  let left = decimal_measurement(x)
  let right = decimal_measurement(y)
  let mut decimal = true
  let mut binary = allow_binary
  for i, v in a {
    decimal = decimal &&
      left
      .mul(decimal_measurement(b[i]))
      .compare(right.mul(decimal_measurement(v))) ==
      0
    binary = binary &&
      precise(x).mul(precise(b[i])).compare(precise(y).mul(precise(v))) == 0
    if !decimal && !binary {
      return false
    }
  }
  true
}

///|
priv struct AxisEvidence {
  target : Double
  refs : MeasurementColumn
  rule : ColumnRule
  score : Int32
}

///|
fn unit_evidence(
  j : Int32,
  values : Array[Double],
  eval : Array[MeasurementColumn],
  reference : Array[MeasurementColumn],
  input : Bool,
) -> AxisEvidence {
  let refs = reference[j]
  let face = Array::makei(refs.readings.length(), fn(i) { i })
  let rule = column_rule(j, values, eval[j], reference, face, input)
  let score = unit_strength(values[j], eval[j], refs, rule, input)
  { target: values[j], refs, rule, score, }
}

///|
fn unit_strength(
  target : Double,
  evaluation : MeasurementColumn,
  refs : MeasurementColumn,
  rule : ColumnRule,
  input : Bool,
) -> Int32 {
  // A real grid marker and a product witness together take precedence.
  match rule {
    Measured(step, _) => {
      if evaluation.step is Some(_) || refs.step is Some(_) {
        // Rank above a protected cut (7) on an inferred grid.
        return 8
      }
      if refs.readings.contains(step) && step != target {
        // The anchor fixes a tick and its immediate neighbors. A
        // genuinely fractional limit has no tick spelling there; a
        // full fit in another unit may supply the missing evidence.
        let n = (target / step).round()
        let delta = target.reinterpret_as_int64() -
          (n * step).reinterpret_as_int64()
        if delta < -1L || delta > 1L {
          return 3
        }
        // A dyadic copy of an observed decimal unit is secondary
        // evidence: its shortest decimal may round a different way.
        return if binary_subdivision(step) { 5 } else { 6 }
      }
    }
    // A shifted copy of an observed decimal marker is secondary even
    // when one peer is off-grid. Otherwise simply halving a mixed
    // column lets the copy override the literal side of that peer.
    Mixed(scale) => return if binary_subdivision(1.0 / scale) { 5 } else { 6 }
    _ => ()
  }
  // A two-point interval can identify its own spacing, even without a
  // marker. Compare the reduced barycentric coordinate, not the number
  // of digits in any one Double. Use only the frontier to identify
  // the interval; a dominated observation is not a third endpoint.
  // Changing units may turn an exact
  // fraction into a neighboring decimal, or vice versa.
  let mut lo = target
  let mut hi = target
  for v in refs.frontier {
    lo = lo.min(v)
    hi = hi.max(v)
  }
  if lo < target &&
    target < hi &&
    refs.frontier.all(fn(v) { v == lo || v == hi || v == target }) {
    // Two consecutive decimal ticks identify the spacing without
    // subdividing it. An unmarked product on a copy cannot move an
    // adjacent target to the exact midpoint of these readings.
    if rule is Literal && (lo + hi) / 2.0 != target {
      for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
        let n = (lo * scale).round()
        if n <= 1.0e6 && n / scale == lo && (n + 1.0) / scale == hi {
          // Mere adjacency is not an observed unit. A primitive
          // measured grid can supply the missing product evidence,
          // except at an observed decimal marker on the scaled axis.
          return if refs.readings.any(fn(v) {
              v == 1.0 / scale || v == 5.0 / scale
            }) {
            5
          } else {
            3
          }
        }
      }
    }
    // An unmarked decimal interval can supersede a marker on a
    // scaled copy only when both inverse conversions independently
    // recover every tick count, with no integer rounding whatsoever.
    if rule is Interval(step, _) && !binary_subdivision(step) {
      let scale = (1.0 / step).round()
      // A binary shift must preserve the decimal spelling as well:
      // an exponent shift alone can manufacture an integral inverse.
      // The unmarked interval is independent evidence only for its
      // own center, not for any other fraction on this scaled grid.
      if !refs.readings.contains(step) &&
        !binary_subdivision(lo) &&
        (lo * scale).round() + (hi * scale).round() ==
        2.0 * (target * scale).round() &&
        [lo, target, hi].all(fn(v) {
          // Inspect every common binary shift, not only the first one.
          for ticks = (lo * scale).round().to_int(), x = v
              ticks > 0
              ticks = ticks / 2, x = x / 2.0 {
            if decimal_measurement(x / 2.0)
              .mul(precise(2.0))
              .compare(decimal_measurement(x)) !=
              0 {
              break false
            }
            if ticks % 4 != 0 {
              break true
            }
          } nobreak {
            true
          }
        }) &&
        [lo, target, hi].all(fn(v) {
          let n = (v * scale).round()
          v * scale == n && v / step == n
        }) {
        // An independently reversible interval outranks the full
        // grid (8), as it did before introducing the cut tier.
        return 9
      }
    }
    // Prefer an independently witnessed product interval to a fine
    // grid obtained by shifting its decimal point. A bound one step
    // away is not itself a product witness and is kept literal.
    if rule is Measured(step, _) && !refs.readings.contains(step) {
      let n = (target / step).round()
      let delta = target.reinterpret_as_int64() -
        (n * step).reinterpret_as_int64()
      let l = (lo / step).round()
      let h = (hi / step).round()
      let scale = (1.0 / step).round()
      if (delta == -1L || delta == 1L) &&
        h <= 1.0e6 &&
        l * step == lo &&
        h * step == hi &&
        (l / scale != lo || h / scale != hi) {
        // A primitive grid or a plain endpoint corroborates the product.
        // A common power of two changes no binary significand.
        // Two products on a finer, nonprimitive grid can instead be
        // artifacts of a binary shift. In that case give their exact
        // decimal midpoint the same weight as a literal midpoint.
        let center = l + h == 2.0 * n
        if primitive_spacing(n.to_int(), [l.to_int(), h.to_int()]) ||
          (
            center &&
            (
              l / scale == lo ||
              h / scale == hi ||
              dyadic_spacing(l.to_int(), h.to_int(), n.to_int())
            )
          ) {
          return 5
        }
        if center &&
          decimal_measurement(lo)
          .add(decimal_measurement(hi))
          .compare(decimal_measurement(target).mul(precise(2.0))) ==
          0 {
          return 2
        }
      }
    }
    let a = rule.peer(lo, refs, input)
    let b = rule.peer(hi, refs, input)
    let gap = b.sub(a)
    if gap.sign() > 0 {
      let coordinate = rule.bound(target).sub(a).div(gap)
      if coordinate.denominator.compare_int(1000000) <= 0 {
        // A change of units alone can manufacture a short decimal
        // fraction. A finer grid which makes both observations
        // multiples of the lower one is not an independent witness
        // against an explicit unit at that endpoint. A literal ratio
        // needs corroboration from the original Double readings.
        let supported = match rule {
          Measured(step, _) => {
            let base = (lo / step).round().to_int()
            base <= 1 ||
            (target / step).round().to_int() % base != 0 ||
            (hi / step).round().to_int() % base != 0
          }
          Interval(_, _) => true
          // A rounded division can produce an exact-looking center
          // even if the unrounded binary gaps differ. Such a copy is
          // not stronger evidence than a directly observed unit.
          Literal if raw_reading(target) =>
            precise(target)
            .sub(precise(lo))
            .compare(precise(hi).sub(precise(lo)).mul(coordinate)) ==
            0
          _ => (target - lo) / (hi - lo) == coordinate.value()
        }
        return if supported { 4 } else { 2 }
      }
    }
  }
  if rule is Measured(step, _) {
    let n = (target / step).round()
    let scale = (1.0 / step).round()
    if n * step == target &&
      n / scale != target &&
      refs.frontier.all(fn(v) {
        v == target || (v * scale).round() / scale == v
      }) {
      return 4
    }
    return 1
  }
  // A copied axis can contain a power of ten merely because a larger
  // tick was rescaled. Prefer a unit which is itself the smallest
  // observation, rather than one requiring sub-unit readings.
  let mut score = 0
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    let step = 1.0 / scale
    if step != target && refs.readings.contains(step) {
      // A distinct reading immediately below the marker is evidence
      // against calibrating it away. It does not identify a smaller
      // unit. Retain the marker's rank and keep both readings exact.
      if refs.frontier.all(fn(v) {
          v > step ||
          v.reinterpret_as_int64() + 1L == step.reinterpret_as_int64()
        }) {
        return 5
      }
      if refs.frontier.all(fn(v) { v >= step }) {
        return 3
      }
      score = 2
    }
  }
  score
}

///|
// A binary shift can produce primitive tick counts solely by removing
// a common factor of two. Compare these spellings only for direct copies;
// do not give a single column, or an unrelated budget, a new unit.
fn preserves_section(a : AxisEvidence, b : AxisEvidence, input : Bool) -> Bool {
  let { target, refs, rule, score, } = a
  let { target: other, refs: other_refs, rule: other_rule, score: other_score, } = b
  if score > 4 ||
    other_score >= 7 ||
    score > other_score ||
    target == other ||
    (score == other_score && (score > 1 || (score == 1 && target < other))) ||
    binary_parts(target).0 != binary_parts(other).0 {
    return false
  }
  let k = other / target
  let mut lo = target
  let mut hi = target
  for i, x in refs.frontier {
    if k * x != other_refs.frontier[i] {
      return false
    }
    lo = lo.min(x)
    hi = hi.max(x)
  }
  if lo == target ||
    hi == target ||
    !refs.frontier.all(fn(x) { x == lo || x == hi || x == target }) {
    return false
  }
  let lower = precise(lo)
  let position = precise(target).sub(lower).div(precise(hi).sub(lower))
  if position.denominator.compare_int(1000000) <= 0 {
    return false
  }
  let w = match supported_share(position, !input) {
    Some(w) if w.denominator.compare_int(2) > 0 => w
    _ => return false
  }
  fn cut(scale : Double) -> Precise {
    let l = decimal_measurement(lo * scale)
    decimal_measurement(target * scale)
    .sub(l)
    .div(decimal_measurement(hi * scale).sub(l))
  }
  let here = cut(1.0)
  let there = cut(k)
  let simpler = here.denominator.compare(there.denominator) < 0
  // A weak tie is not a product certificate. In particular a shift
  // can move two literal limits to opposite sides of the same share.
  if score == other_score {
    return if score == 0 {
      // A binary change of units leaves the exact position fixed. If
      // two literal spellings straddle the supported share, only one
      // of them preserves the strict side of that binary position.
      if rule is Literal &&
        other_rule is Literal &&
        here.compare(w) * there.compare(w) < 0 {
        // A common tick grid is independent evidence even for a
        // non-primitive interval. In that case retain the normal
        // decimal tie-break, not the binary position of a product.
        let grid = section_grid(lo, target, hi) is Spelled ||
          section_grid(lo * k, other, hi * k) is Spelled
        if !grid {
          // A finer common spelling is not a unit certificate, but it
          // distinguishes a mixed decimal/product interval from a copy
          // with no such spelling. Never round the actual coefficients.
          fn spells(scale : Double) -> Bool {
            for n = 10.0; n <= 1.0e9; n = n * 10.0 {
              if spelled_ticks(lo * scale, target * scale, hi * scale, n)
                is Some(_) {
                return true
              }
            }
            false
          }
          let native = spells(1.0)
          if native != spells(k) {
            return native
          }
          return here.compare(w) == position.compare(w)
        }
      }
      target > other &&
      [lo, target, hi].all(fn(x) {
        decimal_measurement(x).denominator.compare(
          decimal_measurement(x * k).denominator,
        ) <=
        0
      })
    } else {
      simpler
    }
  }
  if (if input { here.compare(w) >= 0 } else { here.compare(w) <= 0 }) {
    return false
  }
  // Unlike a unit appearing only on a copy, an observed endpoint
  // identifies its own decimal or half-decimal step. For a subdivision
  // require the upper product and a displaced inverse of the bound.
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    if score <= 3 &&
      (
        lo == 1.0 / scale ||
        (
          lo == 0.5 / scale &&
          (hi / lo).round() * lo == hi &&
          (target / lo).round() != target / lo
        )
      ) {
      // A rounded inverse does not refute a complete product measured
      // in the other column, even on separately supplied tables.
      if other_rule is Measured(step, _) &&
        step == lo * k &&
        (hi / lo).round() * step == hi * k &&
        (other / step).round() * step == other {
        return false
      }
      // A strict decimal cut is evidence only if the proposed rule
      // still enforces it. A finer tick on a shifted copy can put the
      // bound exactly on the share that its literal readings exclude.
      let low = rule.peer(lo, refs, input)
      let limit = low.add(rule.peer(hi, refs, input).sub(low).mul(w))
      let gap = limit.compare(rule.bound(target))
      return if input { gap > 0 } else { gap < 0 }
    }
  }
  if k >= 1.0 {
    return false
  }
  // An exponent shift alone can make the integers of an unmarked
  // mixed grid coprime. If both spellings give exactly the same cut,
  // this is no evidence against a strict literal limit. This exception
  // does not apply to a complete product grid or an observed step.
  if rule is Literal &&
    other_rule is Mixed(scale) &&
    !other_refs.readings.contains(1.0 / scale) &&
    here.compare(there) == 0 {
    // A whole decimal unit at the observed limit is independent of
    // the endpoints. A copy that doubles all three counts cannot
    // invalidate its mixed product evidence.
    if other == 10.0 / scale {
      return false
    }
    if spelled_ticks(lo, target, hi, scale) is Some((l, t, h)) {
      return common_spacing(t, [l, h]) % 2 == 0
    }
  }
  // A calibrated interval can itself be the stronger witness when
  // the rescaled endpoint is mistaken for the unit of that interval.
  if score == 4 {
    return other_score == 6 &&
      simpler &&
      rule is Interval(step, _) &&
      step == lo * k
  }
  // A finer unmarked product cannot supply the missing tick of an
  // already measured interval. Compare the steps in the same units.
  if score == 1 && other_score == 4 {
    if rule is Measured(unit, _) && other_rule is Measured(copy, _) {
      let delta = target.reinterpret_as_int64() -
        ((target / unit).round() * unit).reinterpret_as_int64()
      return copy < k * unit &&
        (delta == 1L || delta == -1L) &&
        (lo / unit).round() * unit == lo &&
        (hi / unit).round() * unit == hi
    }
  }
  displaced_ticks(lo, target, hi, other, k, simpler)
}

///|
fn spelled_ticks(
  lo : Double,
  target : Double,
  hi : Double,
  scale : Double,
) -> (Int32, Int32, Int32)? {
  let l = (lo * scale).round()
  let t = (target * scale).round()
  let h = (hi * scale).round()
  fn fits(v : Double, n : Double) -> Bool {
    n / scale == v || n * (1.0 / scale) == v
  }
  if l >= 1.0 && h <= 1.0e6 && fits(lo, l) && fits(target, t) && fits(hi, h) {
    Some((l.to_int(), t.to_int(), h.to_int()))
  } else {
    None
  }
}

///|
// A copied integer lattice may appear primitive only after cancelling a
// common factor of two. Only consider the coarsest reproducible ticks.
fn displaced_ticks(
  lo : Double,
  target : Double,
  hi : Double,
  other : Double,
  k : Double,
  simpler : Bool,
) -> Bool {
  for scale = 10.0; scale <= 1.0e9; scale = scale * 10.0 {
    if hi * scale > 1.0e6 {
      break
    }
    let (l, t, h) = match spelled_ticks(lo, target, hi, scale) {
      None => continue
      Some(counts) => counts
    }
    let spacing = common_spacing(t, [l, h])
    if spacing % 2 != 0 ||
      spacing % 10 == 0 ||
      (l % 10 != 0 && h % 10 != 0 && t % 10 != 0) {
      return false
    }
    // A shift that needs a finer grid does not establish a new unit.
    if spelled_ticks(lo * k, other, hi * k, scale) is None {
      // Do not supplant an observed first subdivision with a full
      // product witness of its own.
      return simpler &&
        !(lo * k == 0.5 / scale &&
        (hi / lo).round() * lo == hi &&
        (target / lo).round() * lo == target)
    }
    // Two independently reproducible coarser endpoints, or a shared
    // coarse target with a more precise fractional cut on the copy.
    let coarse = 10.0 / scale
    if l % 10 == 0 &&
      h % 10 == 0 &&
      (lo / coarse).round() / (scale / 10.0) == lo &&
      (hi / coarse).round() * coarse == hi &&
      hi != (hi / coarse).round() / (scale / 10.0) {
      return true
    }
    // Compare two inverse spellings only at the same decimal
    // resolution. A change of resolution alone can shorten a cut.
    if !simpler ||
      t % 10 != 0 ||
      (other * scale).round().to_int() % 10 != 0 ||
      target == t.to_double() / scale {
      return false
    }
    let raw = decimal_measurement(target).denominator
    let shifted = decimal_measurement(other).denominator
    let ten = @bigint.BigInt::from_int(10)
    let mut mul = ten
    while !(mul % raw).is_zero() && !(mul % shifted).is_zero() {
      mul = mul * ten
    }
    return (mul % raw).is_zero() && (mul % shifted).is_zero()
  }
  false
}

///|
fn distinct_axes(
  values : Array[Double],
  eval : Array[MeasurementColumn],
  refs : Array[MeasurementColumn],
  actual : Array[Array[Double]],
  input : Bool,
) -> (Array[Int32], Array[Int32], Array[Int32]) {
  let unique : Array[Int32] = []
  let index = []
  for j, v in values {
    let slot = for k, i in unique {
      if refs[i].readings == refs[j].readings &&
        actual.all(fn(row) { row[i] == row[j] }) {
        // Identical reference activities have one binding requirement:
        // the least input allowance or the greatest output demand. Do
        // not let a weaker copy vote on the units of the binding one.
        // Break equal-bound ties independently of column order.
        let tighter = if input { v < values[i] } else { v > values[i] }
        let preferred = match (eval[i].step, eval[j].step) {
          (Some(a), Some(b)) => b < a
          (None, Some(_)) => true
          _ => false
        }
        if tighter || (v == values[i] && preferred) {
          unique[k] = j
        }
        break k
      }
    } nobreak {
      unique.push(j)
      unique.length() - 1
    }
    index.push(slot)
  }
  // First settle the binding bound of each identical column group.
  // Otherwise a later tighter copy can silently change the ratio used
  // to convert an earlier proportional column with a different budget.
  // Binary and shortest-decimal proportionality separately form
  // equivalence relations, but their union is not transitive. Choose
  // representatives in evidence order *before* assigning copies. Only
  // a direct exact match can borrow the representative's coordinate.
  let neighbors : Array[Array[Int32]] = Array::makei(values.length(), fn(_) {
    []
  })
  // A sub-tick interval is priced in shortest decimals. Even an exact
  // exponent shift can change its decimal share; treating such a copy
  // as interchangeable would lose the tighter of two binding margins.
  let sub_tick = unique.map(fn(j) {
    unique.length() > 1 && sub_tick_bracket(actual, j, values[j])
  })
  for pos, i in unique {
    for k in 0..<pos {
      let j = unique[k]
      let allow_binary = !sub_tick[pos] && !sub_tick[k]
      if same_ray(
          values[i],
          values[j],
          refs[i].frontier,
          refs[j].frontier,
          allow_binary,
        ) &&
        (
          refs[i].frontier.length() == refs[i].readings.length() ||
          same_ray(
            values[i],
            values[j],
            actual.map(fn(row) { row[i] }),
            actual.map(fn(row) { row[j] }),
            allow_binary,
          )
        ) {
        neighbors[i].push(j)
        neighbors[j].push(i)
      }
    }
  }
  let order = unique.filter(fn(i) { !neighbors[i].is_empty() })
  // Evaluate each candidate once. Compare unmodified evidence, not a
  // bonus applied to an earlier neighbor: preferences must not chain.
  let evidence : Map[Int32, AxisEvidence] = Map([])
  for i in order {
    evidence[i] = unit_evidence(i, values, eval, refs, input)
  }
  let binding_evidence = Array::make(values.length(), 0)
  for i in order {
    let current = evidence[i]
    // A preference between two weak copies cannot defeat a stronger
    // witness. A protected cut must hold against a strongest direct
    // neighbor, not merely against another spelling of lower rank.
    let mut strongest = current.score
    for j in neighbors[i] {
      strongest = strongest.max(evidence[j].score)
    }
    binding_evidence[i] = if neighbors[i].any(fn(j) {
        evidence[j].score == strongest &&
        preserves_section(current, evidence[j], input)
      }) {
      7
    } else {
      current.score
    }
  }
  order.sort_by(fn(i, j) {
    let evidence = binding_evidence[j].compare(binding_evidence[i])
    if evidence != 0 {
      return evidence
    }
    let coverage = neighbors[j].length().compare(neighbors[i].length())
    if coverage != 0 {
      return coverage
    }
    values[i].compare(values[j])
  })
  let owner = Array::make(values.length(), -1)
  for i in order {
    if owner[i] < 0 {
      owner[i] = i
      for j in neighbors[i] {
        if owner[j] < 0 {
          owner[j] = i
        }
      }
    }
  }
  let axes = unique.filter(fn(i) { owner[i] < 0 || owner[i] == i })
  let slots = Array::make(values.length(), -1)
  for k, i in axes {
    slots[i] = k
    owner[i] = i
  }
  let binding = index.map(fn(k) { unique[k] })
  (axes, binding.map(fn(i) { slots[owner[i]] }), binding)
}

///|
// Equivalent units give proportional decimal columns. This test does not
// compare rounded ratios and never changes the LP's actual coefficients.
fn one_payoff(rows : Array[Array[Double]]) -> Bool {
  let origin = rows[0].map(decimal_measurement)
  for row in rows {
    let first = decimal_measurement(row[0])
    for j in 1..<row.length() {
      if first
        .mul(origin[j])
        .compare(decimal_measurement(row[j]).mul(origin[0])) !=
        0 {
        return false
      }
    }
  }
  true
}

///|
// A negative ratio records reverse conversion without taking a reciprocal:
// division by a rounded reciprocal may identify a different observation.
fn inverse_unit(x : Double, ratio : Double) -> Double {
  if ratio < 0.0 {
    x * -ratio
  } else {
    x / ratio
  }
}

///|
// Directly proportional readings can be specified in either binary
// or shortest-decimal units. Use the same two exact relations as
// same_ray when a change to just one budget separates the axes.
priv enum UnitTransform {
  BinaryScale(Double)
  DecimalScale(Precise)
}

///|
fn UnitTransform::source(self : UnitTransform, x : Double) -> Double {
  match self {
    BinaryScale(ratio) => inverse_unit(x, ratio)
    DecimalScale(factor) => decimal_measurement(x).div(factor).value()
  }
}

///|
fn UnitTransform::destination(self : UnitTransform, x : Double) -> Double {
  match self {
    BinaryScale(ratio) => inverse_unit(x, -ratio)
    DecimalScale(factor) => decimal_measurement(x).mul(factor).value()
  }
}

///|
// Integers and finite dyadic prices such as 2.5 have identical values
// under both interpretations. A converted copy does not improve them.
fn exact_prices(target : Double, values : Array[Double]) -> Bool {
  values.all(fn(x) {
    x == target || precise(x).compare(decimal_measurement(x)) == 0
  })
}

///|
// A proportional reference column is not an independent observation of
// the binding budget. Keep exact prices, including a one-tick miss at
// their common decimal resolution. A product spelling of the actual
// bound at that resolution is independent evidence, unlike a product
// obtained only by converting the bound into a looser coordinate.
fn independent_prices(target : Double, values : Array[Double]) -> Bool {
  if exact_prices(target, values) {
    return true
  }
  for scale = 1.0; scale <= 1.0e9; scale = scale * 10.0 {
    if values.all(fn(x) {
        let n = (x * scale).round()
        x == target || (n < 4503599627370496.0 && n / scale == x)
      }) {
      let n = (target * scale).round()
      let offset = target.reinterpret_as_int64() -
        (n / scale).reinterpret_as_int64()
      // An interpolation can require finer resolution than either
      // endpoint. Stop only on the actual limit or its neighbor.
      if offset == 0L {
        return false
      }
      if offset == -1L || offset == 1L {
        return n > 1.0e6 || n * (1.0 / scale) != target
      }
    }
  }
  false
}

///|
// Loosening a proportional limit must not erase the units of the
// unchanged limit. An exactly reversible proportional change of the readings
// is independent evidence even when the target budgets differ. Do not
// combine the two bounds: each still has its own LP constraint.
fn reference_units(
  j : Int32,
  goals : Array[Double],
  eval : Array[MeasurementColumn],
  columns : Array[MeasurementColumn],
  input : Bool,
  original : ColumnRule,
) -> ColumnRule {
  let target = goals[j]
  // A copy of this budget with just this coordinate changed has no
  // independent trade-off to calibrate. Keep its actual gap in the LP,
  // but do not let it choose (or invalidate) an endpoint conversion.
  fn calibration_rows(frontier : Bool) -> Array[Double] {
    let xs = if frontier { columns[j].frontier } else { columns[j].readings }
    Array::makei(xs.length(), fn(i) {
      let x = xs[i]
      if x == target {
        return x
      }
      // If all the other requirements are met, relaxing one of them
      // cannot turn an alternate spelling of this very limit into an
      // independent endpoint. Do not discard the peer's actual gap.
      let delta = x.reinterpret_as_int64() - target.reinterpret_as_int64()
      let adjacent = delta == 1L || delta == -1L
      let mut tied = false
      for k, col in columns {
        if k == j {
          continue
        }
        let v = if frontier { col.frontier[i] } else { col.readings[i] }
        if v == goals[k] {
          tied = true
          continue
        }
        if !adjacent || (if input { v > goals[k] } else { v < goals[k] }) {
          return x
        }
      }
      if tied {
        target
      } else {
        x
      }
    })
  }
  let values = calibration_rows(true)
  // Use a canonical endpoint. Adjacent floating quotients from two
  // peers can both pass the bidirectional check; row order is not
  // evidence for one quotient over the other.
  let mut first = 0
  for i, x in values {
    if x > values[first] {
      first = i
    }
  }
  if !values.any(fn(v) { v < target }) || !values.any(fn(v) { v > target }) {
    return original
  }
  let exact_quotes = exact_prices(target, values)
  let mut best = -1
  let mut bound = target
  let mut selected = original
  for k, col in columns {
    if k == j {
      continue
    }
    let x0 = values[first]
    let y0 = col.frontier[first]
    // Division may return the neighbor of an exact conversion factor.
    // Try the adjacent representations, but require exact recovery in
    // BOTH directions at every peer. A non-reversible limit may use
    // the other coordinate's exact anchor, but only on its loose side;
    // its own (distinct) decimal budget still enters the actual LP.
    let q = x0.max(y0) / x0.min(y0)
    if q <= 1.0 {
      continue
    }
    // Multiplication by the reciprocal need not round like division
    // by the original factor. Certify both operations independently.
    // An exact decimal conversion of the whole interval, including
    // the target, takes precedence over a floating quotient that
    // would move an exact decimal budget onto an adjacent reading.
    let factor = decimal_measurement(x0).div(decimal_measurement(y0))
    let exact = for i, x in values {
      let other = col.frontier[i]
      // Rows exactly on the bound have no gap on this axis. Their
      // independent allowance on the other axis must not invalidate
      // the scale certified on both sides of this bound.
      if x == target {
        continue
      }
      if decimal_measurement(other).mul(factor).compare(decimal_measurement(x)) !=
        0 {
        break false
      }
    } nobreak {
      true
    }
    let conversion = DecimalScale(factor)
    let decimal_bound = exact &&
      decimal_measurement(conversion.source(target))
      .mul(factor)
      .compare(decimal_measurement(target)) ==
      0
    // Calibrate a looser copy at the binding limit if that limit has
    // a lossless image. Reversing the relaxed budget instead can move
    // the source one tick and reprice the very same endpoints.
    let mapped = decimal_measurement(goals[k]).mul(factor)
    let exact_anchor = exact &&
      (if input { mapped.value() < target } else { mapped.value() > target }) &&
      decimal_measurement(mapped.value()).compare(mapped) == 0
    // An exact decimal inverse and an exact binary inverse can be
    // adjacent. If only the binary one is the original product tick,
    // relaxing its budget must not reprice the unchanged demand. Require
    // exact proportionality at every independent endpoint, not just
    // a pair of reversible floating operations.
    fn product_ray(price : Double) -> Bool {
      if price == conversion.source(target) ||
        (if input { goals[k] <= price } else { goals[k] >= price }) {
        return false
      }
      let trial = goals.copy()
      trial[k] = price
      guard unit_evidence(k, trial, eval, columns, input).rule
        is Measured(step, _) else {
        return false
      }
      let n = (price / step).round()
      if n > 1.0e6 || n * step != price || n / (1.0 / step).round() == price {
        return false
      }
      for i, x in values {
        if x == target {
          continue
        }
        let v = col.frontier[i]
        let count = (v / step).round()
        if count > 1.0e6 ||
          count * step != v ||
          precise(x)
          .mul(precise(price))
          .compare(precise(v).mul(precise(target))) !=
          0 {
          return false
        }
      }
      true
    }
    let mut binary = 0.0
    let mut mapped_bound = 0.0
    for
      (base, offset) in [
        (q, 0L),
        (q, -1L),
        (q, 1L),
        (1.0 / q, 0L),
        (1.0 / q, -1L),
        (1.0 / q, 1L),
      ] {
      if exact_anchor ||
        (decimal_bound && (exact_quotes || literal_counts(target, []))) {
        break
      }
      let unit = (base.reinterpret_as_int64() + offset).reinterpret_as_double()
      if unit == 1.0 ||
        (
          (unit > 1.0e6 || unit < 1.0e-6) &&
          binary_parts(unit).0 != 0x0010000000000000L
        ) {
        continue
      }
      let ratio = if (x0 > y0) == (unit > 1.0) { unit } else { -unit }
      let source = inverse_unit(target, ratio)
      // Where an inverse conversion skips the destination reading,
      // use the closest source on the admissible side. The answer
      // cannot depend on whether a second limit happens to equal it.
      let roundtrip = inverse_unit(source, -ratio)
      let projected = if roundtrip != target && (roundtrip > target) == input {
        (source.reinterpret_as_int64() + (if input { -1L } else { 1L })).reinterpret_as_double()
      } else {
        source
      }
      if projected < 1.0e-9 ||
        projected > 1.0e9 ||
        (
          inverse_unit(projected, -ratio) != target &&
          (inverse_unit(projected, -ratio) > target) == input
        ) {
        continue
      }
      let same = for i, x in values {
        let other = col.frontier[i]
        if x == target {
          continue
        }
        if inverse_unit(x, ratio) != other || inverse_unit(other, -ratio) != x {
          break false
        }
      } nobreak {
        true
      }
      if same &&
        (!decimal_bound || (roundtrip == target && product_ray(source))) &&
        (
          binary == 0.0 ||
          decimal_measurement(unit).denominator.compare(
            decimal_measurement(binary.abs()).denominator,
          ) <
          0
        ) {
        // With multiple exactly reversible operations, prefer the
        // coarsest exact decimal multiplier over its rounded reciprocal.
        binary = ratio
        mapped_bound = projected
      }
    }
    let (ratio, projected) = if binary != 0.0 {
      let transform = BinaryScale(binary)
      let mapped = transform.destination(goals[k])
      let reversible = (if input { mapped < target } else { mapped > target }) &&
        transform.source(mapped) == goals[k]
      (transform, if reversible { goals[k] } else { mapped_bound })
    } else {
      if !exact {
        continue
      }
      // The binding coordinate fixes the common unit. If this is
      // the looser axis, do not round its bound onto the next source
      // tick and thereby replace the observed binding coordinate.
      let cmp = mapped.compare(decimal_measurement(target))
      let v = if (if input { cmp < 0 } else { cmp > 0 }) &&
        (
          decimal_measurement(mapped.value()).compare(mapped) == 0 ||
          (if input {
            mapped.value() < target
          } else {
            mapped.value() > target
          })
        ) {
        goals[k]
      } else {
        let source = conversion.source(target)
        if source < 1.0e-9 ||
          source > 1.0e9 ||
          (
            conversion.destination(source) != target &&
            (conversion.destination(source) > target) == input
          ) {
          continue
        }
        source
      }
      (conversion, v)
    }
    // Compare the same physical bound in both coordinate systems,
    // exactly as for an equal-budget copy. No other target may supply
    // the missing evidence for a grid on an unrelated section.
    let trial = goals.copy()
    trial[k] = projected
    let readings = calibration_rows(false)
    let trial_columns = columns.copy()
    // Both candidates must be scored against the same endpoints.
    if values != columns[j].frontier || readings != columns[j].readings {
      let step = match panel_step(values) {
        None if readings.length() != values.length() => panel_step(readings)
        other => other
      }
      trial_columns[j] = { ..columns[j], readings, frontier: values, step, }
    }
    let own = unit_evidence(j, goals, eval, trial_columns, input)
    // An evaluated row can also appear among the peers. Never count
    // its looser budget as an additional observation of the same axis.
    fn translated(xs : Array[Double]) -> Array[Double] {
      xs.map(fn(x) { if x == target { projected } else { ratio.source(x) } })
    }
    let readings = translated(readings)
    let frontier = translated(values)
    let step = match panel_step(frontier) {
      None if readings.length() != frontier.length() => panel_step(readings)
      other => other
    }
    let col = { ..col, readings, frontier, step, }
    trial_columns[k] = col
    let candidate = unit_evidence(k, trial, eval, trial_columns, input)
    let rule = candidate.rule
    let mut score = candidate.score
    let anchor = ratio.destination(projected)
    // A power-of-two change of units moves only the exponent. A full
    // product grid in that coordinate therefore also reproduces the
    // *observed* binding limit, without any decimal round-trip. Check
    // the actual reference endpoints, not just the rounded quotient.
    fn binary_ticks() -> Bool {
      guard rule is Measured(step, _) else { return false }
      if anchor != target || binary_parts(q).0 != 0x0010000000000000L {
        return false
      }
      for i, v in values {
        let reading = if x0 > y0 { v / q } else { v * q }
        let count = (reading / step).round()
        if count > 1.0e6 ||
          count * step != reading ||
          (v != target && columns[k].frontier[i] != reading) {
          return false
        }
      }
      let count = (projected / step).round()
      count <= 1.0e6 &&
      count * step == projected &&
      projected == (if x0 > y0 { target / q } else { target * q })
    }
    // A product supplied alongside the binding price is not an
    // invented inverse price. Check both reference endpoints before
    // using the tighter tick.
    fn witnessed_tick() -> Bool {
      guard rule is Measured(step, _) else { return false }
      if (projected / step).round() * step != projected {
        return false
      }
      for i, v in values {
        if v != target && ratio.source(v) != columns[k].frontier[i] {
          return false
        }
      }
      // Either the original unit or its converted copy can be the
      // relaxed coordinate. Do not infer a tighter reading from an
      // inverse conversion: require it on the evaluated panel.
      // A decimal round trip may overshoot the binding price on its
      // admissible side. An observed pair still identifies the source
      // tick even if the reconstructed destination differs by one ulp.
      if anchor != target &&
        (if input { projected < goals[k] } else { projected > goals[k] }) {
        for r, price in eval[k].readings {
          if price == projected && eval[j].readings[r] == target {
            return true
          }
        }
      }
      let axis = if anchor == target { k } else { j }
      let tick = if axis == k { projected } else { anchor }
      if (if input { tick >= goals[axis] } else { tick <= goals[axis] }) {
        return false
      }
      // A fractional allowance can also carry the spelling of the
      // product without a second, tighter row. Require an exact short
      // dyadic multiplier, a two-way round trip and an actual spelling
      // distinct from the same fraction of the decimal count. Neither
      // plain decimal prices nor a tick invented by inversion qualify.
      fn corroborates(price : Double) -> Bool {
        if price == tick {
          return true
        }
        if axis != k || (if input { price < tick } else { price > tick }) {
          return false
        }
        let multiplier = price / tick
        let n = (tick / step).round()
        let scale = (1.0 / step).round()
        n <= 1.0e6 &&
        n / scale != tick &&
        precise(multiplier).denominator.compare_int(1000000) <= 0 &&
        tick * multiplier == price &&
        price / multiplier == tick &&
        n * multiplier / scale != price &&
        !literal_counts(price, []) &&
        frontier.all(fn(v) {
          let count = (v / step).round()
          count <= 1.0e6 && count * step == v
        })
      }
      // Only the two readings involved in a conversion identify the
      // price. A change to any other requirement must not remove that
      // evidence. Its actual allowance still constrains the LP.
      let fixed = if axis == k { j } else { k }
      for r, price in eval[axis].readings {
        if eval[fixed].readings[r] == goals[fixed] && corroborates(price) {
          return true
        }
      }
      false
    }
    // A rounded quotient near a short unit is not the observed unit.
    // Its round trip can succeed at both endpoints while shifting the
    // binding price. Test the full conversion, never just the quotient.
    let simple_scale = binary != 0.0 &&
      anchor == target &&
      literal_counts(binary.abs(), [])
    fn direct_scale() -> Bool {
      if !simple_scale {
        return false
      }
      let multiplier = if binary > 0.0 { binary } else { 1.0 / -binary }
      if !literal_counts(multiplier, []) || projected * multiplier != target {
        return false
      }
      for i, v in values {
        if v != target && frontier[i] * multiplier != v {
          return false
        }
      }
      true
    }
    // A complete product in the source unit may be the only spelling
    // that reproduces the observed binding limit. Verify both endpoints
    // and the binding price; the amount of slack is not unit evidence.
    fn converted_tick() -> Bool {
      guard rule is Measured(step, _) else { return false }
      if exact_quotes || !direct_scale() {
        return false
      }
      let scale = (1.0 / step).round()
      let n = (projected / step).round()
      if n > 1.0e6 ||
        n * step != projected ||
        ratio.destination(n / scale) == target {
        return false
      }
      frontier.all(fn(v) {
        let count = (v / step).round()
        count <= 1.0e6 && count * step == v
      })
    }
    // An exact quote agrees in both representations. A rounded
    // copy can be reversible without being decimal-proportional. Do
    // not let it pay a real shortfall, even if several copies compete
    // and one of them looks like a stronger grid than the others.
    // Even with equal limits, a rounded literal conversion is not a
    // more precise quote. Otherwise a smaller unit can change an exact
    // price solely by winning a tie between two uncalibrated columns.
    if original is Literal &&
      rule is Literal &&
      exact_quotes &&
      !exact &&
      score == 0 &&
      precise(target).compare(decimal_measurement(target)) == 0 {
      continue
    }
    // On literal endpoints a reversible quotient adjacent to the
    // decimal ratio must not reprice the endpoints in either direction.
    let literal_pair = original is Literal &&
      rule is Literal &&
      exact &&
      !decimal_bound &&
      binary != 0.0
    let ray = literal_pair &&
      anchor == target &&
      same_ray(target, projected, values, frontier, true)
    if literal_pair &&
      binary_parts(binary.abs()).0 != 0x0010000000000000L &&
      !literal_counts(binary.abs(), []) &&
      !ray {
      continue
    }
    // A price pair actually observed at the binding limit keeps its
    // tie-break after relaxation. Only an exact ray can supersede
    // an independent quote. An inverse alone is not an observation.
    let observed = original is Literal &&
      rule is Literal &&
      (ray || direct_scale()) &&
      (for r, v in eval[k].readings {
        if v == projected && eval[j].readings[r] == target {
          break true
        }
      } nobreak {
        false
      })
    let loose_quote = (
        exact_quotes || (!direct_scale() && independent_prices(target, values))
      ) &&
      (if input { goals[k] > projected } else { goals[k] < projected })
    let decimal_quote = exact &&
      (if input {
        mapped.compare(decimal_measurement(target)) > 0
      } else {
        mapped.compare(decimal_measurement(target)) < 0
      }) &&
      independent_prices(target, values) &&
      literal_counts(projected, frontier.filter(fn(x) { x != projected })) &&
      (rule is Literal || rule is Measured(_, _))
    if original is Literal &&
      (loose_quote || decimal_quote) &&
      !(observed && ray) &&
      !converted_tick() &&
      !binary_ticks() &&
      !witnessed_tick() {
      continue
    }
    // Compare reversible copies at the binding allowance. Giving one
    // copy slack cannot change the spelling used by the other. Do not
    // transfer the actual allowance or override a witnessed grid.
    if anchor == target &&
      (if input { goals[k] > projected } else { goals[k] < projected }) {
      if preserves_section(own, candidate, input) {
        continue
      }
      if preserves_section(candidate, own, input) {
        score = 7
      }
    }
    let mut threshold = own.score
    if anchor != target {
      // A complete product coordinate already measures this allowance
      // and every endpoint. Calibrating it at a different, off-grid
      // limit can make it tighter than the very column it copies.
      if original is Measured(step, _) &&
        (anchor / step).round() * step != anchor &&
        (target / step).round() * step == target &&
        values.all(fn(v) {
          let n = (v / step).round()
          n <= 1.0e6 && n * step == v
        }) {
        continue
      }
      // The mapped source satisfies this bound strictly. A looser
      // limit cannot erase the destination's own unit evidence at
      // the exact, reversible anchor immediately inside the bound.
      trial[j] = anchor
      let evidence = unit_evidence(j, trial, eval, columns, input).score
      // A relaxed destination may sit one ulp from a fine grid. Its
      // spelling alone cannot undo a stronger reversible certificate
      // at the tighter anchor. Keep competing conversions comparable.
      if original is Measured(step, _) &&
        (target / step).round() * step != target {
        threshold = evidence
      }
      if score == 0 || evidence > score {
        continue
      }
    }
    if score < threshold || (score == threshold && projected >= target) {
      continue
    }
    // A proportional column with slack may identify a unit but a
    // plain literal copy is not a reason to discard an independently
    // measured trade-off on the binding axis. Use the same calibration
    // rows for this decision as for the evidence score: a price copy
    // excluded above cannot veto the conversion by supplying a tick.
    if own.score >= 2 &&
      rule is Literal &&
      !observed &&
      (own.rule is Measured(_, _) || own.rule is Interval(_, _) || score <= 3) &&
      (if input { goals[k] > projected } else { goals[k] < projected }) {
      continue
    }
    // A complete interpolation in this coordinate must not be
    // displaced by an adjacent *non-tick* on a looser coordinate.
    if rule is Measured(step, _) &&
      (projected / step).round() * step != projected {
      // When both are displaced limits on the same grid, use the same
      // tie break as for equal budgets. Neither is an exact tick.
      let same_interval = original is Measured(u, _) &&
        u == step &&
        (target / u).round() * u != target &&
        score == own.score &&
        projected < target &&
        simple_scale
      if own.score >= 2 &&
        !same_interval &&
        (original is Interval(_, _) || original is Measured(_, _)) &&
        (if input { goals[k] > projected } else { goals[k] < projected }) {
        continue
      }
      // Dividing a decimal limit by a binary scale can land next to
      // the source tick. If the exact decimal conversion of that tick
      // is the limit itself, keep the exact position, not its neighbor.
      if own.score >= 2 &&
        original is Literal &&
        !col.readings.contains(step) &&
        score == 5 {
        continue
      }
      if original is Literal && binary != 0.0 {
        let tick = decimal_measurement(step).mul(
          precise((projected / step).round()),
        )
        let unit = decimal_measurement(binary.abs())
        let mapped = if binary < 0.0 { tick.div(unit) } else { tick.mul(unit) }
        let cmp = mapped.compare(decimal_measurement(target))
        if cmp == 0 ||
          (
            (if input { cmp < 0 } else { cmp > 0 }) &&
            (if input { goals[k] < projected } else { goals[k] > projected }) &&
            projected == (projected / step).round() / (1.0 / step).round()
          ) {
          continue
        }
      }
    }
    // Scaling literal endpoints does not turn a displaced bound into
    // an exact decimal interpolation. A reversible floating product
    // alone cannot justify that change of meaning.
    if literal_pair &&
      binary_parts(binary.abs()).0 != 0x0010000000000000L &&
      anchor == target &&
      own.score == 0 &&
      !(observed && ray) &&
      score == 4 {
      continue
    }
    // An unmarked product manufactured by scaling literal endpoints
    // is not independent evidence if its counts share a non-binary
    // common divisor and there is no observed unit in either column.
    // An exact ray through the binding price and all endpoints is not
    // a rounded inverse, however. It supplies the same unit evidence as
    // the equal-budget case, even when the exact ratio is not 2^k.
    if exact &&
      !decimal_bound &&
      binary != 0.0 &&
      binary_parts(binary.abs()).0 != 0x0010000000000000L &&
      anchor == target &&
      original is Literal &&
      rule is Measured(step, _) &&
      !col.readings.contains(step) &&
      (projected / step).round() * step == projected {
      let scale = (1.0 / step).round()
      let n = (projected * scale).round().to_int()
      let spacing = common_spacing(
        n,
        col.frontier.map(fn(x) { (x * scale).round().to_int() }),
      )
      if n.to_double() / scale != projected &&
        col.frontier.all(fn(x) {
          x == projected || (x * scale).round() / scale == x
        }) &&
        (spacing & (spacing - 1)) != 0 &&
        !same_ray(target, projected, values, frontier, true) {
        continue
      }
    }
    // First qualify against the original evidence, then rank all
    // qualified conversions. A previously visited copy is not a new
    // observation and cannot change a later candidate's eligibility.
    if score < best || (score == best && projected >= bound) {
      continue
    }
    let factor = decimal_measurement(ratio.destination(projected)).div(
      rule.bound(projected),
    )
    selected = Converted(ratio, factor, col, rule, target)
    bound = projected
    best = score
  }
  selected
}

///|
// A lone product spelling can make a displaced limit look like the
// exact decimal center. Keep the independently measured side when the
// other endpoint is plain and the exact binary gap confirms it.
fn displaced_center(
  refs : MeasurementColumn,
  target : Double,
  step : Double,
) -> Bool {
  let n = (target / step).round()
  let scale = (1.0 / step).round()
  if n * step != n / scale || refs.readings.contains(step) {
    return false
  }
  let delta = target.reinterpret_as_int64() - (n * step).reinterpret_as_int64()
  if delta != 1L && delta != -1L {
    return false
  }
  let mut lo = target
  let mut hi = target
  for v in refs.frontier {
    lo = lo.min(v)
    hi = hi.max(v)
  }
  let l = (lo / step).round()
  let h = (hi / step).round()
  l < n &&
  h <= 1.0e6 &&
  l + h == 2.0 * n &&
  l * step == lo &&
  h * step == hi &&
  (l / scale == lo) != (h / scale == hi) &&
  // If both inverse operations recover the endpoint counts exactly,
  // the independent decimal projection still participates.
  ![lo, hi].all(fn(x) {
    x * scale == (x * scale).round() && x / step == (x * scale).round()
  }) &&
  refs.frontier.all(fn(v) { v == lo || v == hi || v == target }) &&
  decimal_measurement(lo)
  .add(decimal_measurement(hi))
  .compare(decimal_measurement(target).mul(precise(2.0))) ==
  0 &&
  precise(target).mul(precise(2.0)).sub(precise(lo)).sub(precise(hi)).sign() ==
  delta.to_int()
}

///|
// A reversible conversion changes units, not the set of observations
// supporting a grid. Assess a converted coordinate on the same face as
// the source. In particular a product target alone is not a certificate.
fn partial_reading(
  rule : ColumnRule,
  col : MeasurementColumn,
  target : Double,
  face : Array[Int32],
) -> Bool {
  match rule {
    Mixed(_) | Deferred => true
    Measured(step, _) => {
      // A complete grid has its own product witness. The same unit
      // governs a tick and its two neighbors, even with dominated rows.
      let complete = complete_reference_grid(col.frontier, target, step) ||
        displaced_center(col, target, step)
      // A marker supplied only by a dominated row must not remove a
      // feasible literal projection on the original reference surface.
      let inactive = !col.frontier.contains(step) &&
        (target / step).round() / (1.0 / step).round() == target
      !complete &&
      (
        inactive ||
        (
          !col.frontier.contains(step) &&
          (target / step).round() * step != target
        ) ||
        face.any(fn(i) {
          let n = (col.readings[i] / step).round()
          n > 1.0e6 || n * step != col.readings[i]
        })
      )
    }
    Converted(ratio, _, other, inner, _) => {
      let projected = ratio.source(target)
      ratio.destination(projected) == target &&
      partial_reading(inner, other, projected, face)
    }
    // At a literal tick between measured endpoints, an off-grid
    // frontier peer is still entitled to the same projection check
    // as immediately before and after that tick. Otherwise a larger
    // allowance can erase an already feasible fractional mixture.
    Interval(step, _) =>
      col.frontier.any(fn(v) { v != target && (v / step).round() * step != v })
    Literal => false
  }
}

///|
// A partial measurement column cannot certify its own unit. Keep the
// weaker of literal and measured gaps in other ambiguous columns so
// either convention can provide evidence on this side of the model.
fn side_rules(
  values : Array[Double],
  eval : Array[MeasurementColumn],
  refs : Array[MeasurementColumn],
  actual : Array[Array[Double]],
  copies : Array[Array[Bool]],
  ray : Array[Double],
  opposite : Array[Array[Double]],
  input : Bool,
  budget : Int32,
) -> Result[(Array[ColumnRule], Int32, Array[Int32]), DeaError] {
  let all = Array::makei(refs[0].readings.length(), fn(i) { i })
  // Copies contribute zero to every gap on this side. They cannot
  // certify a different interpolation, including in leave-one-out runs.
  let peers = all.filter(fn(i) {
    for j, v in values {
      if refs[j].readings[i] != v {
        return true
      }
    }
    false
  })
  let mut face = if peers.is_empty() { all } else { peers }
  while true {
    let before = face.length()
    face = restrict_face(face, refs, values, input)
    if face.is_empty() {
      face = if peers.is_empty() { all } else { peers }
      break
    }
    if face.length() == before {
      break
    }
  }
  let rules = []
  let constraints = []
  let mut candidates = []
  for j, target in values {
    let col = refs[j]
    let original = column_rule(j, values, eval[j], refs, face, input)
    // A complete fit also supersedes an unmarked interval in which
    // only the endpoints (but not the evaluated value) match the grid.
    let incomplete = match original {
      Literal => true
      Measured(step, _) | Interval(step, _) =>
        !col.readings.contains(step) ||
        (target / step).round() * step != target ||
        partial_reading(original, col, target, face)
      _ => false
    }
    // A floating conversion can round-trip all observations and still
    // change a binding fraction between adjacent readings. Only exact
    // proportionality (already checked by distinct_axes) can identify
    // such coordinates; each other budget retains its own decimal gap.
    let rule = if incomplete &&
      values.length() > 1 &&
      !sub_tick_bracket(actual, j, target) {
      reference_units(j, values, eval, refs, input, original)
    } else {
      original
    }
    rules.push(rule)
    let partial = partial_reading(rule, col, target, face)
    if partial {
      candidates.push(j)
    }
    if face.any(fn(i) {
        if input {
          col.readings[i] > target
        } else {
          col.readings[i] < target
        }
      }) {
      constraints.push((j, partial))
    }
  }
  // A second target budget on the same reference activity is still a
  // single payoff. Compare reference columns, not target coordinates.
  let opposite = if values.length() >= 2 &&
    opposite[0].length() > 1 &&
    rules.any(fn(rule) { !(rule is Literal) }) &&
    one_payoff(opposite) {
    opposite.map(fn(peer) { [peer[0]] })
  } else {
    opposite
  }
  let mut used = 0
  // A supported edge can have two incompatible interpretations. Settle
  // its units on that edge, before unrelated coordinates cut it further.
  // This does not remove any bound from the actual DEA program.
  if values.length() >= 2 && actual.length() >= 3 {
    let (pinned, pivots) = match
      pinned_sections(values, eval, refs, peers, actual, input, budget) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + pivots
    // Resolve independent supporting edges even if another column
    // also has a partial grid. A second possible unit is no reason to
    // discard an exposed edge. Unresolved columns still need their
    // ordinary joint support and projection checks below.
    let settled = Array::make(values.length(), false)
    let decisions = []
    for (column, measured, section, partial_edge) in pinned {
      // Price the supporting section using its own witnesses. A point
      // on the target ordinate cannot certify either interpolation, and
      // changing an unrelated budget cannot turn it into a new witness.
      let independent = Array::makei(actual.length(), fn(i) { i }).filter(fn(
        i,
      ) {
        actual[i][column] != values[column]
      })
      if independent.length() < 3 {
        continue
      }
      let cohort = actual
      let actual = independent.map(fn(i) { actual[i] })
      let costs = independent.map(fn(i) { opposite[i] })
      let opposite = if costs[0].length() > 1 && one_payoff(costs) {
        costs.map(fn(row) { [row[0]] })
      } else {
        costs
      }
      let trial = rules.copy()
      trial[column] = measured
      let conflict = Ref(false)
      let cost = match
        protect_projection(
          ray,
          values,
          refs,
          trial,
          [column],
          actual,
          opposite,
          input,
          budget - used,
          edge=(section, conflict, partial_edge),
        ) {
        Err(e) => return Err(e)
        Ok(n) => n
      }
      used = used + cost
      // The edge settles a preference, not feasibility. Reject a unit
      // that makes the full section empty. A target-ordinate observation
      // cannot price the edge, but can satisfy complementary constraints.
      if conflict.val &&
        trial[column] is Measured(_, _) &&
        section.length() < values.length() {
        let bounds = values.mapi(fn(j, v) {
          let limit = trial[j].bound(v)
          cohort.map(fn(row) {
            let gap = trial[j].peer(row[j], refs[j], input).sub(limit)
            if input {
              gap
            } else {
              gap.neg()
            }
          })
        })
        match nonzero_mixture(bounds, cohort.length(), budget - used) {
          Err(e) => return Err(e)
          Ok((ok, n)) => {
            used = used + n
            if !ok {
              trial[column] = Literal
            }
          }
        }
      }
      if conflict.val {
        decisions.push((column, trial[column], section))
      }
    }
    // Resolve redundancy only between competing prices. A tighter cut
    // which admits no alternative interpretation cannot cancel the only
    // price on a wider face, even when the cut excludes a competitor.
    for (column, rule, section) in decisions {
      if section.length() == 2 &&
        decisions.any(fn(d) {
          d.0 == column &&
          d.2.length() == 2 &&
          d.2[1] != section[1] &&
          weaker_axis(section[1], d.2[1], actual, values, input)
        }) {
        continue
      }
      if !settled[column] || rule is Literal {
        rules[column] = rule
        settled[column] = true
      }
    }
    candidates = candidates.filter(fn(j) { !settled[j] })
  }
  if candidates.is_empty() || constraints.length() < 2 || face.length() < 2 {
    return Ok((rules, used, face))
  }
  let rows = constraints.map(fn(constraint) {
    let (j, was_partial) = constraint
    let partial = was_partial && candidates.contains(j)
    let col = refs[j]
    let rule = rules[j]
    let raw = decimal_measurement(values[j])
    let uncalibrated = rule.uncalibrated()
    let bound = rule.bound(values[j])
    let row = face.map(fn(i) {
      let v = col.readings[i]
      let measured = rule.peer(v, col, input).sub(bound)
      let gap = if input { measured } else { measured.neg() }
      if !partial {
        return gap
      }
      let diff = uncalibrated.peer(v, col, input).sub(raw)
      let literal = if input { diff } else { diff.neg() }
      if gap.compare(literal) < 0 {
        gap
      } else {
        literal
      }
    })
    (j, row)
  })
  for j in candidates {
    let other = []
    for (k, row) in rows {
      if k != j {
        other.push(row)
      }
    }
    if other.is_empty() {
      continue
    }
    let (active, cost) = if other.length() < 2 {
      (face, 0)
    } else {
      match support_union(face, other, budget - used) {
        Err(e) => return Err(e)
        Ok(v) => v
      }
    }
    used = used + cost
    // A peer on this exact limit contributes no gap in either unit.
    // Only frontier readings certified the conversion. Losing an
    // unrelated off-frontier observation is not evidence against it;
    // re-inferring on the destination alone would forget its source.
    if active.length() != face.length() &&
      (
        !(rules[j] is Converted(_, _, _, _, _)) ||
        face.any(fn(i) {
          refs[j].readings[i] != values[j] &&
          !active.contains(i) &&
          refs[j].frontier.contains(refs[j].readings[i])
        })
      ) {
      rules[j] = column_rule(j, values, eval[j], refs, active, input)
    }
    // A partially inferred scale without a unit marker cannot use
    // off-grid observations to prove its own joint interpolation.
    // In particular a decimal peer that does not reproduce by
    // multiplication cannot stand in for a missing product witness.
    if other.length() >= 2 && joint_tradeoff(j, values, refs, copies) {
      let inferred = match rules[j] {
        Mixed(scale) => Some(1.0 / scale)
        Measured(step, _) => Some(step)
        _ => None
      }
      // Count independent restrictions on the original undominated
      // peers, not column labels. A dominated row may be the only
      // difference between two copies of the same activity. Keep both
      // actual inequalities, including their separate budgets, below.
      fn independent_cuts() -> Bool {
        let cuts = []
        for (k, _) in rows {
          if copies[k][j] {
            continue
          }
          // Count only a cut that a jointly supported peer can exceed.
          // A proportional or weaker copy is not another trade-off.
          if !active.any(fn(i) {
              let x = refs[k].readings[i]
              if (if input { x <= values[k] } else { x >= values[k] }) {
                return false
              }
              // A row worse than this limit but offering no saving on
              // any other axis is not an independent trade-off. All its
              // gaps still enter the simultaneous mixture test below.
              for h, limit in values {
                let v = refs[h].readings[i]
                if (if input { v < limit } else { v > limit }) {
                  return true
                }
              }
              false
            }) ||
            same_ray(
              values[j],
              values[k],
              active.map(fn(i) { refs[j].readings[i] }),
              active.map(fn(i) { refs[k].readings[i] }),
              true,
            ) ||
            weaker_axis(k, j, actual, values, input) {
            continue
          }
          if cuts.any(fn(i) { !copies[k][i] }) {
            return true
          }
          cuts.push(k)
        }
        false
      }
      if inferred is Some(step) &&
        !refs[j].readings.contains(step) &&
        !eval[j].readings.contains(step) &&
        (values[j] / step).round() * step == values[j] &&
        (values[j] / step).round() / (1.0 / step).round() == values[j] &&
        active.any(fn(i) {
          let v = refs[j].readings[i]
          let n = (v / step).round()
          n <= 1.0e6 && n * step != v && n / (1.0 / step).round() == v
        }) &&
        independent_cuts() {
        match
          tick_mixture(
            face,
            refs[j],
            values[j],
            step,
            Measured(step, tick_unit(values[j], step)),
            input,
            other,
            budget - used,
          ) {
          Err(e) => return Err(e)
          Ok((supported, pivots)) => {
            used = used + pivots
            if !supported {
              rules[j] = Literal
              continue
            }
          }
        }
      }
    }
    let step = match rules[j] {
      Mixed(scale) => 1.0 / scale
      // Only a product target requires an exact tick interpolation.
      // A fractional target did not contribute evidence to its unit.
      Measured(step, _) if (values[j] / step).round() * step == values[j] &&
        !active.all(fn(i) {
          let v = refs[j].readings[i]
          let n = (v / step).round()
          n <= 1.0e6 && n * step == v
        }) &&
        (values[j] / step).round() / (1.0 / step).round() != values[j] => step
      _ => continue
    }
    match
      tick_mixture(
        face,
        refs[j],
        values[j],
        step,
        rules[j],
        input,
        other,
        budget - used,
      ) {
      Err(e) => return Err(e)
      Ok((supported, pivots)) => {
        used = used + pivots
        // An independently witnessed unit is valid between ticks. It
        // must not disappear at a product tick just because interpolation
        // there uses a fractional peer too. Projection checks still apply.
        let readings = refs[j].readings
        if !supported &&
          !(rules[j] is Measured(_, _) &&
          readings.contains(step) &&
          reference_grid(
            readings,
            active,
            values[j],
            (1.0 / step).round(),
            step,
          )) {
          // A looser product spelling cannot invalidate an interval
          // witnessed independently at the stricter decimal bound.
          // Retain the actual slack, not a snapped product coordinate.
          if rules[j] is Measured(_, _) {
            let scale = (1.0 / step).round()
            let ticks = (values[j] / step).round()
            let decimal = ticks / scale
            if (if input { decimal < values[j] } else { decimal > values[j] }) &&
              bracketing_ticks(refs[j].frontier, values[j], scale, step) {
              let trial = values.copy()
              trial[j] = decimal
              if split_step(j, trial, refs, active, input) is Interval(unit, _) &&
                unit == step {
                rules[j] = Interval(step, ticks)
                continue
              }
            }
          }
          rules[j] = Literal
        }
      }
    }
  }
  if candidates.any(fn(j) {
      rules[j] is Measured(_, _) ||
      rules[j] is Mixed(_) ||
      rules[j] is Interval(_, _) ||
      rules[j] is Converted(_, _, _, _, _)
    }) {
    match
      protect_projection(
        ray,
        values,
        refs,
        rules,
        candidates,
        actual,
        opposite,
        input,
        budget - used,
      ) {
      Err(e) => return Err(e)
      Ok(cost) => used = used + cost
    }
  }
  Ok((rules, used, face))
}

///|
// Find every peer positive in *some* feasible mixture, not just in one
// optimum. For A lambda <= 0, lambda >= 0 the objective sum of unmarked
// weights is zero or unbounded. Each improving ray witnesses at least one
// new peer. Reuse the exact zero-RHS tableau and charge all pivots once.
fn support_union(
  face : Array[Int32],
  rows : Array[Array[Precise]],
  budget : Int32,
) -> Result[(Array[Int32], Int32), DeaError] {
  let n = face.length()
  let t = Tableau::new(rows, Array::make(rows.length(), precise(0.0)), n)
  let costs = Array::makei(t.columns, fn(j) {
    precise(if j < n { 1.0 } else { 0.0 })
  })
  while true {
    match t.optimize_or_ray(costs, t.columns, budget) {
      Err(e) => return Err(e)
      Ok(None) => break
      Ok(Some(j)) => {
        costs[j] = precise(0.0)
        for i, basic in t.basis {
          if t.rows[i][j].sign() < 0 {
            costs[basic] = precise(0.0)
          }
        }
      }
    }
  }
  let supported = []
  for j, i in face {
    if costs[j].sign() == 0 {
      supported.push(i)
    }
  }
  // Let the main LP report an impossible fixed face as infeasible.
  Ok((if supported.is_empty() { face } else { supported }, t.iterations))
}

///|
// Pointwise support does not imply simultaneous interpolation. Require a
// single nonzero mixture of distinct ticks at the target, respecting ALL
// other bounds. A zero-RHS cone admits such a mixture iff its sum of
// off-target weights is unbounded. Target-ordinate peers may satisfy
// complementary bounds, but cannot supply evidence for their own tick.
fn tick_mixture(
  face : Array[Int32],
  col : MeasurementColumn,
  target : Double,
  step : Double,
  rule : ColumnRule,
  input : Bool,
  other : Array[Array[Precise]],
  budget : Int32,
) -> Result[(Bool, Int32), DeaError] {
  let keep = []
  let gap = []
  let nt = (target / step).round()
  let bound = rule.bound(target)
  for k, i in face {
    let v = col.readings[i]
    if v == target {
      continue
    }
    // A literal target never moves. Check the proposed mixed coefficients
    // together, including off-grid decimals that can actually bind. An
    // isolated unit witness cannot certify a mixture violating another axis.
    if rule is Mixed(_) {
      keep.push(k)
      gap.push(rule.peer(v, col, input).sub(bound))
    } else {
      let n = (v / step).round()
      if n != nt && n <= 1.0e6 && n * step == v {
        keep.push(k)
        gap.push(precise(n - nt))
      }
    }
  }
  if keep.length() < 2 {
    return Ok((false, 0))
  }
  let witnesses = keep.length()
  for k, i in face {
    if col.readings[i] == target {
      keep.push(k)
      gap.push(precise(0.0))
    }
  }
  let rows = other.map(fn(row) { keep.map(fn(k) { row[k] }) })
  // Literal targets do not supply a missing tick. A supported mixture
  // strictly inside the bound is just as valid as one at equality.
  // Only a product-only target must be interpolated on the tick itself.
  if input || !(rule is Mixed(_)) {
    rows.push(gap)
  }
  if !input || !(rule is Mixed(_)) {
    rows.push(gap.map(fn(v) { v.neg() }))
  }
  nonzero_mixture(rows, keep.length(), budget, witnesses~)
}

///|
// Only the intersection of the final bounds is meaningful. Protect the
// literal projection in one solve per convention, never with a different
// mixture for each column. Copies on the fixed side cannot certify ticks
// but may be essential for complementary production on the other side.
fn protect_projection(
  ray : Array[Double],
  values : Array[Double],
  refs : Array[MeasurementColumn],
  rules : Array[ColumnRule],
  candidates : Array[Int32],
  actual : Array[Array[Double]],
  opposite : Array[Array[Double]],
  input : Bool,
  budget : Int32,
  edge? : (Array[Int32], Ref[Bool], Bool),
) -> Result[Int32, DeaError] {
  // Compare conventions on one fixed calibration cohort. This helper
  // chooses units only; the final LP uses exactly the requested peers.
  let all = Array::makei(actual.length(), fn(i) { i })
  let keep = []
  let original = []
  let adjusted = []
  fn column_gaps(j : Int32, target : Double) -> Array[Precise] {
    let rule = rules[j]
    let col = refs[j]
    let bound = rule.bound(target)
    actual.map(fn(peer) {
      let v = peer[j]
      let diff = rule.peer(v, col, input).sub(bound)
      if input {
        diff
      } else {
        diff.neg()
      }
    })
  }
  for j, rule in rules {
    if edge is Some((section, _, _)) && !section.contains(j) {
      let free = Array::make(actual.length(), precise(0.0))
      adjusted.push(free)
      original.push(free)
      continue
    }
    let row = column_gaps(j, values[j])
    adjusted.push(row)
    if !candidates.contains(j) || rule is Literal || rule is Deferred {
      original.push(row)
      continue
    }
    let raw = decimal_measurement(values[j])
    let uncalibrated = rule.uncalibrated()
    let literal = actual.map(fn(peer) {
      let v = peer[j]
      let diff = uncalibrated.peer(v, refs[j], input).sub(raw)
      if input {
        diff
      } else {
        diff.neg()
      }
    })
    // A purely relaxing conversion cannot be responsible for a loss.
    if all.any(fn(k) { row[k].compare(literal[k]) > 0 }) {
      keep.push(j)
      original.push(literal)
    } else {
      original.push(row)
    }
  }
  if keep.is_empty() {
    return Ok(0)
  }
  let payoffs = radial_payoffs(all, opposite, input)
  let (old, cost) = match radial_payoff(original, payoffs, budget) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  if old.sign() == 0 {
    return Ok(cost)
  }
  let (best, spent) = match radial_payoff(adjusted, payoffs, budget - cost) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let mut used = cost + spent
  // The tick witnesses alone pin only a partial face. With competing
  // payoffs, compare the two *complete* sections on the same ray. A
  // redundant coordinate must not cast a vote for either convention.
  if edge is Some((section, conflict, true)) && best.sign() > 0 {
    if payoffs.length() > 1 {
      let scores = projection_scores(opposite, ray, input)
      for j, target in values {
        if section.contains(j) {
          continue
        }
        let gaps = column_gaps(j, target)
        adjusted[j] = gaps
        original[j] = gaps
      }
      let (raw, c) = match radial_payoff(original, scores, budget - used) {
        Err(e) => return Err(e)
        Ok(val) => val
      }
      used = used + c
      let (grid, d) = match radial_payoff(adjusted, scores, budget - used) {
        Err(e) => return Err(e)
        Ok(val) => val
      }
      conflict.val = true
      if raw.compare(grid) > 0 {
        rules[section[0]] = Literal
      }
      return Ok(used + d)
    }
    let better = tick_dominance(section, actual, rules[section[0]], input)
    if better is Some(grid) {
      conflict.val = true
      if !grid {
        rules[section[0]] = Literal
      }
      return Ok(used)
    }
  }
  if payoffs.length() == 1 && (edge is None || best.value() != old.value()) {
    // A strict single payoff orders two alternatives directly. A tie
    // still needs the same-side comparison: directional and slack models
    // can distinguish projections with the same radial objective.
    if edge is Some((_, conflict, _)) && best.sign() > 0 {
      conflict.val = true
    }
    if best.compare(old) >= 0 {
      return Ok(used)
    }
  } else if best.sign() > 0 {
    // A single radial objective cannot order two tradeoff frontiers.
    // Retain the witnessed grid only when it covers the literal model.
    let (grid_covers, forward) = match
      preserves_projections(
        adjusted,
        original,
        payoffs,
        keep,
        budget - used,
        weights_only=edge is Some(_),
      ) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + forward
    if grid_covers {
      return Ok(used)
    }
    let (literal_covers, reverse) = match
      preserves_projections(
        original,
        adjusted,
        payoffs,
        keep,
        budget - used,
        weights_only=edge is Some(_),
      ) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + reverse
    if !literal_covers {
      if edge is Some((section, conflict, partial_edge)) {
        conflict.val = true
        // A line through ticks alone cannot exclude a non-tick reading
        // on its improving side. Where both conventions lose some peer
        // mixtures, only a global supporting plane warrants overriding
        // the supplied decimal values for such a tradeoff.
        if partial_edge {
          rules[section[0]] = Literal
          return Ok(used)
        }
        let (prefer, pivots) = match
          edge_preference(
            section,
            original,
            adjusted,
            actual,
            input,
            budget - used,
          ) {
          Err(e) => return Err(e)
          Ok(v) => v
        }
        used = used + pivots
        if prefer is Some(grid) {
          if !grid {
            rules[section[0]] = Literal
          }
          return Ok(used)
        }
      }
      // Never price an improvement using the evaluation row's budget:
      // even a strictly redundant bound could change the preferred face.
      // Compare both conventions in exactly the same reference units.
      let fixed = radial_payoffs(all, actual, !input)
      let scores = if edge is Some(_) {
        [joint_gain(payoffs, [])]
      } else {
        [joint_gain(fixed, keep), joint_gain(payoffs, [])]
      }
      for score in scores {
        let (before, c) = match
          radial_payoff(original, [score], budget - used) {
          Err(e) => return Err(e)
          Ok(v) => v
        }
        used = used + c
        let (after, d) = match radial_payoff(adjusted, [score], budget - used) {
          Err(e) => return Err(e)
          Ok(v) => v
        }
        used = used + d
        // Compare only the evidence at public resolution. Feasibility,
        // pivot choices and actual DEA objectives remain exact.
        if after.value() > before.value() {
          return Ok(used)
        }
        if after.value() < before.value() {
          break
        }
      } nobreak {
        return Ok(used)
      }
    }
  }
  for j in keep {
    rules[j] = rules[j].uncalibrated()
  }
  Ok(used)
}

///|
// Maximizing the minimum output ratio gives expansion. For contraction
// shift every negated input ratio by the same constant so the payoff is
// positive for any nonempty convex section, including extreme ratios.
fn projection_scores(
  opposite : Array[Array[Double]],
  ray : Array[Double],
  input : Bool,
) -> Array[Array[Precise]] {
  let shares = ray.mapi(fn(j, limit) {
    let unit = decimal_measurement(limit)
    opposite.map(fn(peer) { decimal_measurement(peer[j]).div(unit) })
  })
  if input {
    return shares
  }
  let mut top = precise(1.0)
  for row in shares {
    for q in row {
      if q.compare(top) > 0 {
        top = q
      }
    }
  }
  let hi = top.add(precise(1.0))
  shares.map(fn(row) { row.map(fn(q) { hi.sub(q) }) })
}

///|
// For one payoff, require a common level across the tick witnesses,
// no worse than every non-tick on each varying auxiliary coordinate.
fn tick_dominance(
  section : Array[Int32],
  actual : Array[Array[Double]],
  rule : ColumnRule,
  input : Bool,
) -> Bool? {
  let step = match rule {
    Measured(step, _) => step
    _ => return None
  }
  let ticks = actual.filter(fn(row) {
    let x = row[section[0]]
    let n = (x / step).round()
    n <= 1.0e6 && n * step == x
  })
  if ticks.is_empty() || ticks.length() == actual.length() {
    return None
  }
  let mut evidence = false
  for j in 0..<actual[0].length() {
    if section.contains(j) {
      continue
    }
    if actual.all(fn(row) { row[j] == actual[0][j] }) {
      continue
    }
    if ticks.any(fn(row) { row[j] != ticks[0][j] }) {
      return Some(false)
    }
    evidence = true
    let limit = ticks[0][j]
    for row in actual {
      let x = row[section[0]]
      let n = (x / step).round()
      if n <= 1.0e6 && n * step == x {
        continue
      }
      if (input && row[j] < limit) || (!input && row[j] > limit) {
        return Some(false)
      }
    }
  }
  if evidence {
    Some(true)
  } else {
    None
  }
}

///|
// On an exposed edge compare each unchanged observation separately.
// A common positive shift permits minimization with a maximization LP;
// remove it before comparing at the resolution of the original readings.
fn edge_preference(
  section : Array[Int32],
  original : Array[Array[Precise]],
  adjusted : Array[Array[Precise]],
  actual : Array[Array[Double]],
  input : Bool,
  budget : Int32,
) -> Result[(Bool?, Int32), DeaError] {
  let all = Array::makei(actual.length(), fn(i) { i })
  let mut used = 0
  // Target copies are legal LP peers, not independent witnesses.
  // An auxiliary dimension may distinguish two exposed faces even
  // when its demand is redundant. Compare attainable levels, never
  // a sum of slacks priced by those demands.
  let independent = all.filter(fn(k) { original[section[0]][k].sign() != 0 })
  let raw = original.map(fn(row) { independent.map(fn(k) { row[k] }) })
  let grid = adjusted.map(fn(row) { independent.map(fn(k) { row[k] }) })
  let mut use_grid = false
  let auxiliary = []
  for j in 0..<original.length() {
    if section.contains(j) {
      continue
    }
    let data = independent.map(fn(i) { decimal_measurement(actual[i][j]) })
    if data.all(fn(v) { v.compare(data[0]) == 0 }) {
      continue
    }
    let mut offset = precise(0.0)
    if input {
      for v in data {
        if v.compare(offset) > 0 {
          offset = v
        }
      }
      offset = offset.add(offset)
    }
    let score = if input { data.map(fn(v) { offset.sub(v) }) } else { data }
    let mut low = score[0]
    let mut high = score[0]
    for v in score {
      if v.compare(low) < 0 {
        low = v
      }
      if v.compare(high) > 0 {
        high = v
      }
    }
    let span = high.sub(low)
    auxiliary.push(score.map(fn(v) { precise(1.0).add(v.sub(low).div(span)) }))
    let (a, c) = match radial_payoff(raw, [score], budget - used) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + c
    let (b, d) = match radial_payoff(grid, [score], budget - used) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + d
    if a.sign() == 0 || b.sign() == 0 {
      break
    }
    let before = a.sub(offset).value()
    let after = b.sub(offset).value()
    if before > after {
      // Independent literal evidence takes precedence in a conflict.
      // Never combine alternative peer coefficients into a third LP.
      return Ok((Some(false), used))
    }
    use_grid = use_grid || after > before
  }
  // Independent extrema need not belong to the same mixture. Also
  // compare the best simultaneous fractions of the observed ranges.
  // The positive offset distinguishes zero gain from infeasibility.
  if auxiliary.length() > 1 {
    let (a, c) = match radial_payoff(raw, auxiliary, budget - used) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + c
    let (b, d) = match radial_payoff(grid, auxiliary, budget - used) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    used = used + d
    if a.value() > b.value() {
      return Ok((Some(false), used))
    }
  }
  Ok((if use_grid { Some(true) } else { None }, used))
}

///|
// Two sufficient certificates for replacing the measured model:
// (1) Every feasible measured mixture still works with the same weights.
// (2) ONE literal mixture simultaneously matches the upper bounds of
//     all measured payoffs. The coordinate optima are only bounds, not
//     a purported feasible combination. Both directions share the
//     same pivot allowance with the final DEA model.
fn preserves_projections(
  literal : Array[Array[Precise]],
  measured : Array[Array[Precise]],
  payoffs : Array[Array[Precise]],
  changed : Array[Int32],
  budget : Int32,
  weights_only~ : Bool = false,
) -> Result[(Bool, Int32), DeaError] {
  let n = payoffs[0].length()
  let mut used = 0
  let mut lost = false
  for j in changed {
    // A componentwise relaxation already certifies this constraint.
    let tighter = for i in 0..<n {
      if literal[j][i].compare(measured[j][i]) > 0 {
        break true
      }
    } nobreak {
      false
    }
    if !tighter {
      continue
    }
    let t = Tableau::new(
      measured,
      Array::make(measured.length(), precise(0.0)),
      n,
    )
    let cost = literal[j] + Array::make(t.columns - n, precise(0.0))
    match t.optimize_or_ray(cost, t.columns, budget - used) {
      Err(e) => return Err(e)
      Ok(ray) => {
        used = used + t.iterations
        if ray is Some(_) {
          lost = true
          break
        }
      }
    }
  }
  // On a supporting edge the other same-side constraints are still
  // to come. Matching a payoff with different weights is not a proof
  // those weights survive a subsequent restriction of the edge.
  if !lost || weights_only {
    return Ok((!lost, used))
  }
  let combined = literal.copy()
  for p in payoffs {
    match radial_payoff(measured, [p], budget - used) {
      Err(e) => return Err(e)
      Ok((bound, count)) => {
        used = used + count
        combined.push(p.map(fn(v) { bound.sub(v) }))
      }
    }
  }
  match nonzero_mixture(combined, n, budget - used) {
    Err(e) => Err(e)
    Ok((ok, count)) => Ok((ok, used + count))
  }
}

///|
// Compare the same normalized reference activities on every ray.
// Column midranges are invariant to repeated peers and changes of units.
// They put every positive value in (0,2), even for asymmetric tradeoffs.
// A common offset of 2 makes contraction payoffs strictly positive
// without changing the order of mixtures at unit mass.
fn radial_payoffs(
  face : Array[Int32],
  opposite : Array[Array[Double]],
  input : Bool,
) -> Array[Array[Precise]] {
  let payoffs = []
  for j, initial in opposite[face[0]] {
    let mut low = initial
    let mut peak = initial
    for i in face {
      if opposite[i][j] < low {
        low = opposite[i][j]
      }
      if opposite[i][j] > peak {
        peak = opposite[i][j]
      }
    }
    let unit = decimal_measurement(peak)
      .add(decimal_measurement(low))
      .div(precise(2.0))
    let row = face.map(fn(i) {
      let share = decimal_measurement(opposite[i][j]).div(unit)
      if input {
        share
      } else {
        precise(2.0).sub(share)
      }
    })
    payoffs.push(row)
  }
  payoffs
}

///|
// Maximize a single lower bound on all payoffs. Sum(lambda) <= 1
// avoids a phase-I solve: any nonzero optimum must use unit mass,
// while an empty convex section has optimum zero. No rounded factors
// or peer weights are used to decide which measurement rule survives.
fn radial_payoff(
  bounds : Array[Array[Precise]],
  payoffs : Array[Array[Precise]],
  budget : Int32,
) -> Result[(Precise, Int32), DeaError] {
  let n = bounds[0].length()
  let rows = bounds.map(fn(row) { row + [precise(0.0)] })
  for row in payoffs {
    rows.push(row.map(fn(v) { v.neg() }) + [precise(1.0)])
  }
  rows.push(Array::make(n, precise(1.0)) + [precise(0.0)])
  let rhs = Array::make(rows.length(), precise(0.0))
  rhs[rows.length() - 1] = precise(1.0)
  let t = Tableau::new(rows, rhs, n + 1)
  let costs = Array::make(t.columns, precise(0.0))
  costs[n] = precise(1.0)
  match t.optimize(costs, t.columns, budget) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  for i, basic in t.basis {
    if basic == n {
      return Ok((t.rhs[i], t.iterations))
    }
  }
  Ok((precise(0.0), t.iterations))
}

///|
fn nonzero_mixture(
  rows : Array[Array[Precise]],
  n : Int32,
  budget : Int32,
  witnesses? : Int32,
) -> Result[(Bool, Int32), DeaError] {
  let t = Tableau::new(rows, Array::make(rows.length(), precise(0.0)), n)
  let count = witnesses.unwrap_or(n)
  let costs = Array::makei(t.columns, fn(k) {
    precise(if k < count { 1.0 } else { 0.0 })
  })
  match t.optimize_or_ray(costs, t.columns, budget) {
    Err(e) => Err(e)
    Ok(ray) => Ok((ray is Some(_), t.iterations))
  }
}

///|
// A repeated or constant coordinate adds no information about a tradeoff.
// One common positive offset also covers a completely empty score.
fn joint_gain(
  rows : Array[Array[Precise]],
  skip : Array[Int32],
) -> Array[Precise] {
  let score = Array::make(rows[0].length(), precise(1.0))
  let seen = []
  for j, row in rows {
    if skip.contains(j) ||
      row.all(fn(v) { v.compare(row[0]) == 0 }) ||
      repeated_gain(seen, row) {
      continue
    }
    seen.push(row)
    for i, v in row {
      score[i] = score[i].add(v)
    }
  }
  score
}

///|
// Repeating an unchanged dimension must not give it extra votes.
fn repeated_gain(seen : Array[Array[Precise]], row : Array[Precise]) -> Bool {
  seen.any(fn(other) {
    for i, v in row {
      if v.compare(other[i]) != 0 {
        return false
      }
    }
    true
  })
}

///|
// Find a supporting line through the target with positive slope in gap
// coordinates: p*u + v >= 0, p>0. Negative and positive u respectively
// bound p from above and below. Equality at two distinct measured ticks
// certifies interpolation without rounding a weight or a slope.
fn pinned_sections(
  values : Array[Double],
  eval : Array[MeasurementColumn],
  refs : Array[MeasurementColumn],
  peers : Array[Int32],
  actual : Array[Array[Double]],
  input : Bool,
  budget : Int32,
) -> Result[(Array[(Int32, ColumnRule, Array[Int32], Bool)], Int32), DeaError] {
  let mut used = 0
  let found : Array[(Int32, ColumnRule, Array[Int32], Bool)] = []
  for j, target in values {
    let rule = column_rule(j, values, eval[j], refs, peers, input)
    guard rule is Measured(step, _) else { continue }
    if (target / step).round() * step != target ||
      complete_reference_grid(refs[j].frontier, target, step) {
      continue
    }
    let col = refs[j]
    let bound = rule.bound(target)
    let u = actual.map(fn(row) {
      let gap = rule.peer(row[j], col, input).sub(bound)
      if input {
        gap
      } else {
        gap.neg()
      }
    })
    for k, limit in values {
      if k == j {
        continue
      }
      let mut lower = precise(0.0)
      let mut upper : Precise? = None
      let mut left = false
      let mut right = false
      let valid = for i, row in actual {
        let gap = decimal_measurement(row[k]).sub(decimal_measurement(limit))
        let v = if input { gap } else { gap.neg() }
        if u[i].sign() == 0 {
          if v.sign() < 0 {
            break false
          }
          continue
        }
        let slope = v.neg().div(u[i])
        let n = (row[j] / step).round()
        let tick = n <= 1.0e6 && n * step == row[j]
        if u[i].sign() > 0 {
          let cmp = slope.compare(lower)
          if cmp >= 0 {
            lower = slope
            right = tick || (cmp == 0 && right)
          }
        } else {
          let cmp = match upper {
            None => -1
            Some(hi) => slope.compare(hi)
          }
          if cmp <= 0 {
            upper = Some(slope)
            left = tick || (cmp == 0 && left)
          }
        }
      } nobreak {
        true
      }
      if valid &&
        left &&
        right &&
        lower.sign() > 0 &&
        upper is Some(hi) &&
        hi.compare(lower) == 0 {
        found.push((j, rule, [j, k], false))
      }
    }
    // After direct global edges, identify the section pinned by the
    // ticks themselves before extra bounds can force other weights to
    // zero. Otherwise merely relaxing such a bound can change units.
    // Projection comparisons always use all independent witnesses.
    for tick_only in [true, false] {
      if found.any(fn(entry) { entry.0 == j }) {
        break
      }
      let ix = Array::makei(actual.length(), fn(i) { i }).filter(fn(i) {
        let n = (actual[i][j] / step).round()
        !tick_only || (n <= 1.0e6 && n * step == actual[i][j])
      })
      if tick_only && ix.length() == actual.length() {
        continue
      }
      let actual = ix.map(fn(i) { actual[i] })
      let u = ix.map(fn(i) { u[i] })
      let (section, cost) = match
        supporting_section(values, actual, input, j, u, step, budget - used) {
        Err(e) => return Err(e)
        Ok(v) => v
      }
      used = used + cost
      if !section.is_empty() {
        found.push((j, rule, section, tick_only))
      }
    }
  }
  Ok((found, used))
}

///|
// Generalize the two-axis test without enumerating subsets of axes.
// For gaps A*w <= 0, w >= 0, maximize -u*w. A positive ray means u is
// not pinned. At zero the dual slack prices certify u + p*A >= 0;
// every positive price identifies another necessarily tight constraint.
// Ignore bounds with no adverse reading; keep those that force zeros.
fn supporting_section(
  values : Array[Double],
  actual : Array[Array[Double]],
  input : Bool,
  j : Int32,
  u : Array[Precise],
  step : Double,
  budget : Int32,
) -> Result[(Array[Int32], Int32), DeaError] {
  let ticks = []
  let mut left = false
  let mut right = false
  for i, row in actual {
    let n = (row[j] / step).round()
    if u[i].sign() != 0 && n <= 1.0e6 && n * step == row[j] {
      ticks.push(i)
      left = left || u[i].sign() < 0
      right = right || u[i].sign() > 0
    }
  }
  if !left || !right {
    return Ok(([], 0))
  }
  let axes = []
  let rows = []
  for k, v in values {
    if j == k {
      continue
    }
    let bound = decimal_measurement(v)
    let row = actual.map(fn(peer) {
      let gap = decimal_measurement(peer[k]).sub(bound)
      if input {
        gap
      } else {
        gap.neg()
      }
    })
    if row.any(fn(x) { x.sign() > 0 }) {
      axes.push(k)
      rows.push(row)
    }
  }
  if rows.is_empty() {
    return Ok(([], 0))
  }
  let n = actual.length()
  let t = Tableau::new(rows, Array::make(rows.length(), precise(0.0)), n)
  let costs = u.map(fn(x) { x.neg() }) +
    Array::make(rows.length(), precise(0.0))
  match t.optimize_or_ray(costs, t.columns, budget) {
    Err(e) => return Err(e)
    Ok(Some(_)) => return Ok(([], t.iterations))
    Ok(None) => ()
  }
  let section = [j]
  let witness = [ticks.map(fn(k) { u[k] })]
  for i, k in axes {
    if t.reduced_cost(costs, n + i).sign() < 0 {
      section.push(k)
      witness.push(ticks.map(fn(h) { rows[i][h] }))
    }
  }
  // A separating hyperplane could instead certify an empty face.
  // Require actual, distinct ticks to interpolate on this section.
  match nonzero_mixture(witness, ticks.length(), budget - t.iterations) {
    Err(e) => Err(e)
    Ok((ok, cost)) => Ok((if ok { section } else { [] }, t.iterations + cost))
  }
}

///|
// A bound implied by another axis cannot provide a second independent
// supporting line. Use signed gaps from each limit, so changing the
// origin or units of either coordinate does not change the result.
fn weaker_axis(
  k : Int32,
  j : Int32,
  actual : Array[Array[Double]],
  values : Array[Double],
  input : Bool,
) -> Bool {
  let bound = decimal_measurement(values[k])
  let gaps = actual.map(fn(row) {
    let d = decimal_measurement(row[k]).sub(bound)
    if input {
      d
    } else {
      d.neg()
    }
  })
  // One-sided constraints may force particular weights to zero. Keep
  // their distinct zero sets in the joint feasibility calculation.
  if !gaps.any(fn(d) { d.sign() > 0 }) || !gaps.any(fn(d) { d.sign() < 0 }) {
    return false
  }
  let bound = decimal_measurement(values[j])
  // Find the least positive scale p with gap[k] <= p * gap[j]
  // on every observation where gap[k] is positive.
  let mut scale = precise(0.0)
  let other = []
  let possible = for i, row in actual {
    let d = decimal_measurement(row[j]).sub(bound)
    let gap = if input { d } else { d.neg() }
    other.push(gap)
    if gaps[i].sign() > 0 {
      if gap.sign() <= 0 {
        break false
      }
      let ratio = gaps[i].div(gap)
      if ratio.compare(scale) > 0 {
        scale = ratio
      }
    }
  } nobreak {
    true
  }
  if !possible {
    return false
  }
  // Negative gap[j] gives an upper bound on p. A strict difference
  // prevents two proportional copies from eliminating each other.
  let mut strict = false
  for i, gap in other {
    let cmp = gaps[i].compare(scale.mul(gap))
    if cmp > 0 {
      break false
    }
    if cmp < 0 {
      strict = true
    }
  } nobreak {
    strict
  }
}
