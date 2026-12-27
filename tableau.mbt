///|
priv struct LinearSolution {
  values : Array[Double]
  exact : Array[Precise]
  primary : Precise
  secondary : Precise
  objective : Double
  slack_objective : Double
  iterations : Int32
}

///|
// A zero-cost column equal to a convex combination of two peers, less
// a sparse list of certified adjustments to their constraint values.
priv struct Mixture {
  a : Int32
  b : Int32
  w : Precise
  corrections : Array[(Int32, Precise)]
}

///|
// Apply the same linear operation to a transformed row or a vector
// of dual prices. The slack columns encode the original unit vectors.
fn Mixture::column(self : Mixture, row : Array[Precise], n : Int32) -> Precise {
  let x = row[self.a]
  let mut v = x.add(row[self.b].sub(x).mul(self.w))
  for (j, gap) in self.corrections {
    v = v.sub(row[n + j].mul(gap))
  }
  v
}

///|
priv struct Tableau {
  rows : Array[Array[Precise]]
  rhs : Array[Precise]
  basis : Array[Int32]
  columns : Int32
  artificial_start : Int32
  mixtures : Array[Mixture]
  slots : Array[Int32]
  mut iterations : Int32
}

///|
fn Tableau::new(
  a : Array[Array[Precise]],
  b : Array[Precise],
  n : Int32,
  mixtures~ : Array[Mixture] = [],
) -> Tableau {
  let m = b.length()
  let mut extra = 0
  for x in b {
    if x.sign() < 0 {
      extra = extra + 1
    }
  }
  // At most m columns can be basic. One spare slot suffices even
  // when a 128-peer panel supplies thousands of matching pairs.
  let slots = Array::make(mixtures.length().min(m + 1), -1)
  let start = n + m + slots.length()
  let columns = start + extra
  let rows = []
  let rhs = []
  let basis = []
  let mut art = start
  for i in 0..<m {
    let row = Array::make(columns, precise(0.0))
    let sign = if b[i].sign() < 0 { -1.0 } else { 1.0 }
    for j in 0..<n {
      row[j] = if sign < 0.0 { a[i][j].neg() } else { a[i][j] }
    }
    row[n + i] = precise(sign)
    if sign < 0.0 {
      row[art] = precise(1.0)
      basis.push(art)
      art = art + 1
    } else {
      basis.push(n + i)
    }
    rows.push(row)
    rhs.push(b[i].abs())
  }
  {
    rows,
    rhs,
    basis,
    columns,
    artificial_start: start,
    mixtures,
    slots,
    iterations: 0,
  }
}

///|
// Keep Bland order independent of allocation: peers, slacks, implicit
// mixtures (in original order), then artificial variables.
fn Tableau::order(self : Tableau, index : Int32) -> Int32 {
  let first = self.artificial_start - self.slots.length()
  if index < first {
    return index
  }
  if index >= self.artificial_start {
    return index + self.mixtures.length()
  }
  first + self.slots[index - first]
}

///|
// Price the implicit columns only after all ordinary entering candidates
// have been exhausted. A zero primary reduced cost is mandatory during
// slack refinement. No hidden pivots or approximate acceptance test.
fn Tableau::price_mixtures(
  self : Tableau,
  costs : Array[Precise],
  primary : Array[Precise]?,
) -> Int32 {
  let first = self.artificial_start - self.slots.length()
  let n = first - self.rows.length()
  fn prices(c : Array[Precise]) -> Array[Precise] {
    Array::makei(first, fn(j) { self.reduced_cost(c, j).sub(c[j]) })
  }
  let scores = prices(costs)
  let original = primary.map(prices)
  for k, mix in self.mixtures {
    if mix.column(scores, n).sign() <= 0 {
      continue
    }
    if original is Some(v) && mix.column(v, n).sign() != 0 {
      continue
    }
    for i, key in self.slots {
      if key < 0 {
        self.slots[i] = k
        for row in self.rows {
          row[first + i] = mix.column(row, n)
        }
        return first + i
      }
    }
  }
  -1
}

///|
fn Tableau::pivot(
  self : Tableau,
  leaving : Int32,
  entering : Int32,
) -> Result[Unit, DeaError] {
  let pivot = self.rows[leaving][entering]
  if pivot.sign() == 0 {
    return Err(Numerical("unstable pivot"))
  }
  self.rhs[leaving] = self.rhs[leaving].div(pivot)
  for j in 0..<self.columns {
    self.rows[leaving][j] = self.rows[leaving][j].div(pivot)
  }
  for i in 0..<self.rows.length() {
    if i == leaving {
      continue
    }
    let factor = self.rows[i][entering]
    self.rhs[i] = self.rhs[i].sub(factor.mul(self.rhs[leaving]))

    for j in 0..<self.columns {
      self.rows[i][j] = self.rows[i][j].sub(factor.mul(self.rows[leaving][j]))
      if !self.rows[i][j].valid() {
        return Err(Numerical("tableau overflow"))
      }
    }
    self.rows[i][entering] = precise(0.0)
    if self.rhs[i].sign() < 0 {
      return Err(Numerical("lost primal feasibility"))
    }
  }
  self.rows[leaving][entering] = precise(1.0)
  let first = self.artificial_start - self.slots.length()
  let old = self.basis[leaving]
  if old >= first && old < self.artificial_start {
    self.slots[old - first] = -1
    for row in self.rows {
      row[old] = precise(0.0)
    }
  }
  self.basis[leaving] = entering
  self.iterations = self.iterations + 1
  Ok(())
}

///|
fn Tableau::reduced_cost(
  self : Tableau,
  costs : Array[Precise],
  column : Int32,
) -> Precise {
  let mut reduced = costs[column]
  for i in 0..<self.rows.length() {
    let cost = costs[self.basis[i]]
    if cost.sign() != 0 {
      reduced = reduced.sub(cost.mul(self.rows[i][column]))
    }
  }
  reduced
}

///|
fn Tableau::optimize(
  self : Tableau,
  costs : Array[Precise],
  allowed : Int32,
  budget : Int32,
  primary? : Array[Precise],
) -> Result[Unit, DeaError] {
  match self.optimize_or_ray(costs, allowed, budget, primary?) {
    Ok(None) => Ok(())
    Ok(Some(_)) => Err(Unbounded)
    Err(e) => Err(e)
  }
}

///|
// At an unbounded objective retain the entering variable. Its column
// encodes a feasible ray alongside the current basic variables.
fn Tableau::optimize_or_ray(
  self : Tableau,
  costs : Array[Precise],
  allowed : Int32,
  budget : Int32,
  primary? : Array[Precise],
) -> Result[Int32?, DeaError] {
  while true {
    // Bland's first improving column and basis-index tie break avoid cycling.
    let mut entering = -1
    for j in 0..<allowed {
      let reduced = self.reduced_cost(costs, j)
      if !reduced.valid() {
        return Err(Numerical("nonfinite reduced cost"))
      }
      if reduced.sign() > 0 {
        if primary is Some(original) &&
          self.reduced_cost(original, j).sign() != 0 {
          continue
        }
        entering = j
        break
      }
    }
    if entering < 0 && !self.mixtures.is_empty() {
      entering = self.price_mixtures(costs, primary)
    }
    if entering < 0 {
      return Ok(None)
    }
    if self.iterations >= budget {
      return Err(IterationLimit)
    }
    let mut leaving = -1
    let mut ratio = precise(0.0)
    for i in 0..<self.rows.length() {
      let coefficient = self.rows[i][entering]
      if coefficient.sign() > 0 {
        let candidate = self.rhs[i].div(coefficient)
        if leaving < 0 ||
          candidate.compare(ratio) < 0 ||
          (
            candidate.compare(ratio) == 0 &&
            self.order(self.basis[i]) < self.order(self.basis[leaving])
          ) {
          leaving = i
          ratio = candidate
        }
      }
    }
    if leaving < 0 {
      return Ok(Some(entering))
    }
    match self.pivot(leaving, entering) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  } nobreak {
    Ok(None)
  }
}

///|
/// Internal bounded maximization of c*x subject to A*x <= b and x >= 0.
/// Public callers supply only validated and scaled DEA models.
fn solve_model(
  a : Array[Array[Precise]],
  b : Array[Precise],
  c : Array[Double],
  budget : Int32,
  slack_weights~ : Array[Precise] = [],
  mixtures~ : Array[Mixture] = [],
  alternatives~ : Array[(Int32, Array[Precise])] = [],
  limits~ : Array[Precise] = [],
  blocked~ : Map[Int32, Array[Bool]] = Map([]),
) -> Result[LinearSolution, DeaError] {
  let n = c.length()
  if n == 0 ||
    n + mixtures.length().min(b.length() + 1) > 192 ||
    a.length() != b.length() ||
    b.length() == 0 ||
    b.length() > 96 ||
    slack_weights.length() > b.length() ||
    budget < 0 ||
    budget > 50000 {
    return Err(Invalid("internal model size or iteration budget invalid"))
  }
  for row in a {
    if row.length() != n {
      return Err(Invalid("internal ragged model"))
    }
    for x in row {
      if !x.valid() {
        return Err(Numerical("nonfinite coefficient"))
      }
    }
  }
  for x in b {
    if !x.valid() {
      return Err(Numerical("nonfinite bound"))
    }
  }
  for x in c {
    if !finite(x) {
      return Err(Numerical("nonfinite objective"))
    }
  }
  if !alternatives.is_empty() {
    return solve_readings(
      a, b, c, budget, slack_weights, mixtures, alternatives, limits, blocked,
    )
  }
  solve_tableau(a, b, c, budget, slack_weights, mixtures, [0])
}

///|
// The input size check belongs to the supplied model. A master may
// include extra support inequalities, each drawn from a finite set of
// peer breakpoints. Every solve charges the same pivot counter.
fn solve_tableau(
  a : Array[Array[Precise]],
  b : Array[Precise],
  c : Array[Double],
  budget : Int32,
  slack_weights : Array[Precise],
  mixtures : Array[Mixture],
  spent : Array[Int32],
) -> Result[LinearSolution, DeaError] {
  let n = c.length()
  let t = Tableau::new(a, b, n, mixtures~)
  let phase_one = Array::make(t.columns, precise(0.0))
  for j in t.artificial_start..<t.columns {
    phase_one[j] = precise(-1.0)
  }
  match t.optimize(phase_one, t.artificial_start, budget) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let mut artificial_mass = precise(0.0)
  for i in 0..<t.rows.length() {
    if t.basis[i] >= t.artificial_start {
      artificial_mass = artificial_mass.add(t.rhs[i])
    }
  }
  if artificial_mass.sign() > 0 {
    spent[0] += t.iterations
    return Err(Infeasible)
  }
  // Remove artificial basic columns at zero without discarding genuine constraints.
  for i in 0..<t.rows.length() {
    if t.basis[i] >= t.artificial_start {
      let mut entering = -1
      let mut largest = precise(0.0)
      for j in 0..<t.artificial_start {
        if !t.basis.contains(j) && t.rows[i][j].abs().compare(largest) > 0 {
          entering = j
          largest = t.rows[i][j].abs()
        }
      }
      if entering >= 0 {
        if t.iterations >= budget {
          return Err(IterationLimit)
        }
        match t.pivot(i, entering) {
          Err(e) => return Err(e)
          Ok(_) => ()
        }
      }
    }
  }
  let costs = Array::make(t.columns, precise(0.0))
  for j in 0..<n {
    costs[j] = precise(c[j])
  }
  match t.optimize(costs, t.artificial_start, budget) {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let secondary = Array::make(t.columns, precise(0.0))
  if !slack_weights.is_empty() {
    for i, weight in slack_weights {
      if !weight.valid() || weight.sign() <= 0 {
        return Err(Numerical("invalid slack weight"))
      }
      secondary[n + i] = weight
    }
    match t.optimize(secondary, t.artificial_start, budget, primary=costs) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  }
  // Verify reduced costs after termination and absence of artificial basic mass.
  for j in 0..<t.artificial_start {
    let reduced = t.reduced_cost(costs, j)
    if !reduced.valid() || reduced.sign() > 0 {
      return Err(Numerical("optimal tableau reduced-cost residual"))
    }
    if !slack_weights.is_empty() && reduced.sign() == 0 {
      let extra = t.reduced_cost(secondary, j)
      if !extra.valid() || extra.sign() > 0 {
        return Err(Numerical("slack objective reduced-cost residual"))
      }
    }
  }
  for i in 0..<t.rows.length() {
    if t.basis[i] >= t.artificial_start && t.rhs[i].sign() != 0 {
      return Err(Numerical("nonzero artificial variable after optimization"))
    }
  }
  let exact = Array::make(n, precise(0.0))
  let mut primary = precise(0.0)
  for i in 0..<t.rows.length() {
    if t.basis[i] < n {
      exact[t.basis[i]] = exact[t.basis[i]].add(t.rhs[i])
      if c[t.basis[i]] != 0.0 {
        primary = primary.add(t.rhs[i].mul(costs[t.basis[i]]))
      }
    } else if t.basis[i] >= n + b.length() && t.basis[i] < t.artificial_start {
      let mix = mixtures[t.slots[t.basis[i] - n - b.length()]]
      let high = t.rhs[i].mul(mix.w)
      exact[mix.a] = exact[mix.a].add(t.rhs[i].sub(high))
      exact[mix.b] = exact[mix.b].add(high)
    }
  }
  let values = exact.map(fn(x) { x.value().max(0.0) })
  let mut objective = 0.0
  for j in 0..<n {
    objective = objective + c[j] * values[j]
  }
  if !finite(objective) {
    return Err(Numerical("nonfinite objective result"))
  }
  // Independently evaluate the original inequalities, not the transformed rows.
  for i in 0..<a.length() {
    let mut lhs = 0.0
    for j in 0..<n {
      lhs = lhs + a[i][j].value() * values[j]
    }
    let bound = b[i].value()
    if !finite(lhs) ||
      !finite(bound) ||
      lhs > bound + 1.0e-7 * (1.0 + bound.abs()) {
      return Err(Numerical("original constraint residual"))
    }
  }
  // Independently read the weighted slacks from the terminal basis rather
  // than trusting a subtraction of nearly equal projected measurements.
  let mut slack_objective = 0.0
  let mut total = precise(0.0)
  if !slack_weights.is_empty() {
    for i, column in t.basis {
      if secondary[column].sign() != 0 {
        total = total.add(secondary[column].mul(t.rhs[i]))
      }
    }
    slack_objective = total.value()
    if !finite(slack_objective) {
      return Err(Numerical("nonfinite slack objective"))
    }
  }
  spent[0] += t.iterations
  Ok({
    exact,
    primary,
    secondary: total,
    values,
    objective,
    slack_objective,
    iterations: t.iterations,
  })
}

///|
priv struct ReadingAxis {
  index : Int32
  peers : Int32
  choices : Array[Array[Precise]]
  forbidden : Array[Precise]?
}

///|
fn reading_dot(a : Array[Precise], b : Array[Precise]) -> Precise {
  let mut sum = precise(0.0)
  for i, x in a {
    if x.sign() != 0 && b[i].sign() != 0 {
      sum = sum.add(x.mul(b[i]))
    }
  }
  sum
}

///|
// A homogeneous LP either admits an improving ray or has optimum zero.
// Use the same exact pivot counter as the primary and secondary solves.
fn reading_ray(
  rows : Array[Array[Precise]],
  costs : Array[Precise],
  budget : Int32,
  spent : Array[Int32],
) -> Result[Array[Precise]?, DeaError] {
  let zero = precise(0.0)
  let n = costs.length()
  let t = Tableau::new(rows, Array::make(rows.length(), zero), n)
  let objective = costs + Array::make(t.columns - n, zero)
  let ray = match t.optimize_or_ray(objective, t.columns, budget - spent[0]) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  spent[0] += t.iterations
  guard ray is Some(enter) else { return Ok(None) }
  let result = Array::make(n, zero)
  if enter < n {
    result[enter] = precise(1.0)
  }
  for i, k in t.basis {
    if k < n {
      result[k] = t.rows[i][enter].neg()
    }
  }
  Ok(Some(result))
}

///|
// One side of the target. Each plan must meet ALL its signed limits
// per unit mass. Different complete plans can have different readings
// and different projections on the opposite side of the technology.
priv struct ReadingSide {
  axes : Array[Int32]
  fixed : Array[Array[Precise]]
  margins : Array[Array[Precise]]
  fees : Array[Array[Array[Precise]]]
  columns : Array[Array[Precise]]
  mandatory : Bool
}

///|
// Price a separating inequality on the cone of complete plans. Start
// with componentwise minima, then resolve a row only when its cheapest
// complete interpretation cannot justify this ray. This avoids building
// the Cartesian product of all possible reading assignments.
fn ReadingSide::price(
  self : ReadingSide,
  pending : Array[ReadingAxis],
  prices : Array[Precise],
  budget : Int32,
  spent : Array[Int32],
) -> Result[Array[Precise]?, DeaError] {
  let peers = pending[self.axes[0]].peers
  fn visit(choices : Array[Int32]) -> Result[Array[Precise]?, DeaError] {
    let constraints = self.fixed.copy()
    let score = Array::makei(peers, fn(i) { prices[i].sub(prices[peers + i]) })
    for h, k in self.axes {
      let choice = choices[h]
      let margin = self.margins[h]
      if choice < 0 {
        constraints.push(margin)
        continue
      }
      if choice == 1 && pending[k].forbidden is Some(row) {
        constraints.push(row)
      }
      let fee = self.fees[h][choice]
      let q = prices[2 * peers + h]
      constraints.push(Array::makei(peers, fn(i) { margin[i].add(fee[i]) }))
      for i, v in fee {
        score[i] = score[i].sub(q.mul(v))
      }
    }
    let weights = match reading_ray(constraints, score, budget, spent) {
      Err(e) => return Err(e)
      Ok(None) => return Ok(None)
      Ok(Some(v)) => v
    }
    let column = weights + weights.map(fn(v) { v.neg() })
    let mut split = -1
    let mut feasible = true
    for h, k in self.axes {
      let mut cost = reading_dot(self.fees[h][0], weights)
      if choices[h] != 0 {
        let other = reading_dot(self.fees[h][1], weights)
        let allowed = match pending[k].forbidden {
          Some(mask) => reading_dot(mask, weights).sign() == 0
          None => true
        }
        if allowed && (choices[h] == 1 || other.compare(cost) < 0) {
          cost = other
        }
      }
      column.push(cost.neg())
      if cost.sign() > 0 && choices[h] < 0 {
        if cost.add(reading_dot(self.margins[h], weights)).sign() > 0 {
          feasible = false
          split = h
        } else if split < 0 && prices[2 * peers + h].sign() > 0 {
          split = h
        }
      }
    }
    if feasible && reading_dot(column, prices).sign() > 0 {
      return Ok(Some(column))
    }
    if split < 0 {
      return Err(Numerical("inconsistent reading price"))
    }
    for choice in 0..<2 {
      let next = choices.copy()
      next[split] = choice
      match visit(next) {
        Err(e) => return Err(e)
        Ok(Some(v)) => return Ok(Some(v))
        Ok(None) => ()
      }
    }
    Ok(None)
  }
  visit(Array::make(self.axes.length(), -1))
}

///|
// If the support partitions by minimizing reading, try that explicit
// decomposition first. The LP below is still needed when a peer's
// weight must be shared between plans or an entire row costs more.
fn ReadingSide::direct_partition(
  self : ReadingSide,
  pending : Array[ReadingAxis],
  weights : Array[Precise],
) -> Bool {
  let signatures : Array[Array[Bool]] = []
  let groups : Array[Array[Precise]] = []
  for i, w in weights {
    if w.sign() == 0 {
      continue
    }
    let signature = self.fees.map(fn(axis) { axis[0][i].sign() > 0 })
    let group = for k, v in signatures {
      if signature == v {
        break groups[k]
      }
    } nobreak {
      let part = Array::make(weights.length(), precise(0.0))
      signatures.push(signature)
      groups.push(part)
      part
    }
    group[i] = w
  }
  for h, group in groups {
    if self.fixed.any(fn(row) { reading_dot(row, group).sign() > 0 }) ||
      self.margins.any(fn(row) { reading_dot(row, group).sign() > 0 }) {
      return false
    }
    for k, j in self.axes {
      if signatures[h][k] &&
        pending[j].forbidden is Some(row) &&
        reading_dot(row, group).sign() > 0 {
        return false
      }
    }
  }
  true
}

///|
// A plan contributes its peer weights and nonnegative surcharges over
// the optimistic rows. By cone separation, (lambda, s) is covered iff
// every p.lambda <= q.s which holds on the plans also holds here
// (p free, q >= 0). Generate only the columns needed to prove this.
fn ReadingSide::separator(
  self : ReadingSide,
  pending : Array[ReadingAxis],
  upper : Array[Precise],
  n : Int32,
  budget : Int32,
  spent : Array[Int32],
) -> Result[Array[Precise]?, DeaError] {
  let peers = pending[self.axes[0]].peers
  let weights = Array::makei(peers, fn(i) { upper[i] })
  if self.direct_partition(pending, weights) {
    return Ok(None)
  }
  let costs = weights +
    weights.map(fn(x) { x.neg() }) +
    self.axes.map(fn(k) { upper[n + k].neg() })
  while true {
    let prices = match reading_ray(self.columns, costs, budget, spent) {
      Err(e) => return Err(e)
      Ok(None) => return Ok(None)
      Ok(Some(v)) => v
    }
    match self.price(pending, prices, budget, spent) {
      Err(e) => return Err(e)
      Ok(Some(column)) => self.columns.push(column)
      Ok(None) => {
        let cut = Array::make(upper.length(), precise(0.0))
        for i in 0..<peers {
          cut[i] = prices[i].sub(prices[peers + i])
        }
        for h, k in self.axes {
          cut[n + k] = prices[2 * peers + h].neg()
        }
        // This homogeneous separator has arbitrary positive scale.
        // Keep its exact half-space but bound the coefficients before
        // the independent binary64 residual check. Unscaled prices
        // near 1e16 would cancel with an error of order one.
        let mut scale = precise(1.0)
        for x in cut {
          if x.abs().compare(scale) > 0 {
            scale = x.abs()
          }
        }
        if scale.compare(precise(1.0)) > 0 {
          for i, x in cut {
            cut[i] = x.div(scale)
          }
        }
        if reading_dot(cut, upper).sign() <= 0 {
          return Err(Numerical("nonseparating reading certificate"))
        }
        return Ok(Some(cut))
      }
    }
  } nobreak {
    Ok(None)
  }
}

///|
// Whole rows remain available outside the normalized target face (for
// instance on a super-efficiency ray). When the LP itself already implies
// the side limits per unit mass, the convex hull includes every such row.
fn reading_sides(
  pending : Array[ReadingAxis],
  rows : Array[Array[Precise]],
  b : Array[Precise],
  limits : Array[Precise],
  mixtures : Array[Mixture],
) -> Array[ReadingSide] {
  let sides = []
  for sign in [1, -1, 0] {
    let axes = []
    for k, axis in pending {
      let s = if axis.index < limits.length() {
        limits[axis.index].sign()
      } else {
        0
      }
      if s == sign {
        axes.push(k)
      }
    }
    if axes.is_empty() {
      continue
    }
    let peers = pending[axes[0]].peers
    let mut mandatory = false
    for j in limits.length()..<b.length() {
      if b[j].sign() == -sign {
        mandatory = true
      }
    }
    let fixed = []
    let margins = []
    let fees = []
    for j, limit in limits {
      if limit.sign() != sign {
        continue
      }
      let row = rows[j]
      if b[j].compare(limit) > 0 ||
        (row.length() > peers && row[peers].sign() < 0) {
        mandatory = false
      }
      if axes.any(fn(k) { pending[k].index == j }) {
        continue
      }
      let gap = Array::makei(peers, fn(i) { row[i].sub(limit) })
      if gap.any(fn(x) { x.sign() > 0 }) {
        fixed.push(gap)
      }
    }
    for k in axes {
      let axis = pending[k]
      let row = rows[axis.index]
      if sign != 0 {
        margins.push(
          Array::makei(peers, fn(i) { row[i].sub(limits[axis.index]) }),
        )
      }
      fees.push(
        axis.choices.map(fn(v) {
          Array::makei(peers, fn(i) { v[i].sub(row[i]) })
        }),
      )
    }
    sides.push(ReadingSide::{
      axes,
      fixed,
      margins,
      fees,
      columns: [],
      mandatory: mandatory && mixtures.is_empty(),
    })
  }
  sides
}

///|
// Start with an optimistic row for each axis. A nonnegative surcharge
// restores its actual activity, including in the slack objective. Price
// only violated supports and branch only if every reading fails at the
// current optimum. All master solves share one pivot budget.
fn solve_readings(
  a : Array[Array[Precise]],
  b : Array[Precise],
  c : Array[Double],
  budget : Int32,
  slack : Array[Precise],
  mixtures : Array[Mixture],
  alternatives : Array[(Int32, Array[Precise])],
  limits : Array[Precise],
  blocked : Map[Int32, Array[Bool]],
) -> Result[LinearSolution, DeaError] {
  let spent = [0]
  let rows = a.copy()
  let pending : Array[ReadingAxis] = []
  let seen = Array::make(a.length(), false)
  for (j, alt) in alternatives {
    if j < 0 ||
      j >= a.length() ||
      seen[j] ||
      alt.length() > c.length() ||
      !alt.all(fn(v) { v.valid() }) {
      return Err(Invalid("invalid alternate measurement row"))
    }
    seen[j] = true
    let row = a[j]
    let relaxed = row.copy()
    let mut distinct = false
    for i, v in alt {
      let cmp = v.compare(row[i])
      if cmp != 0 {
        distinct = true
      }
      if cmp < 0 {
        relaxed[i] = v
      }
    }
    if !distinct {
      continue
    }
    rows[j] = relaxed
    let forbidden = blocked
      .get(j)
      .map(fn(mask) { mask.map(fn(v) { precise(if v { 1.0 } else { 0.0 }) }) })
    pending.push({
      index: j,
      peers: alt.length(),
      choices: [row, alt],
      forbidden,
    })
  }
  let sides = reading_sides(pending, rows, b, limits, mixtures)
  let n = c.length()
  let size = n + pending.length()
  let zero = precise(0.0)
  let master = rows.map(fn(row) { row + Array::make(pending.length(), zero) })
  let objective = c + Array::make(pending.length(), 0.0)
  for k, axis in pending {
    master[axis.index][n + k] = precise(1.0)
  }
  let mut winner : LinearSolution? = None
  fn search(
    matrix : Array[Array[Precise]],
    rhs : Array[Precise],
    locked : Array[Int32],
    hull : Array[Bool],
  ) -> Result[Unit, DeaError] {
    while true {
      let upper = match
        solve_tableau(
          matrix,
          rhs,
          objective,
          budget - spent[0],
          slack,
          mixtures,
          spent,
        ) {
        Ok(v) => v
        Err(Infeasible) => return Ok(())
        Err(e) => return Err(e)
      }
      if winner is Some(old) {
        let cmp = upper.primary.compare(old.primary)
        if cmp < 0 || (cmp == 0 && upper.secondary.compare(old.secondary) <= 0) {
          return Ok(())
        }
      }
      let mut repeat = false
      for g, side in sides {
        let mut bad = -1
        if !hull[g] {
          for h, k in side.axes {
            let axis = pending[k]
            let j = axis.index
            let mut allowed = upper.exact[n + k]
            // A priced pair may have reduced the activity of this row.
            // Its reconstructed peer weights alone omit that credit.
            // In that case use the LP's explicit surcharge instead.
            if j >= slack.length() &&
              !mixtures.any(fn(m) {
                m.corrections.any(fn(entry) { entry.0 == j })
              }) {
              allowed = b[j].sub(reading_dot(rows[j], upper.exact))
            }
            if reading_dot(side.fees[h][0], upper.exact).compare(allowed) <= 0 {
              continue
            }
            if reading_dot(side.fees[h][1], upper.exact).compare(allowed) <= 0 {
              if axis.forbidden is Some(mask) &&
                reading_dot(mask, upper.exact).sign() > 0 {
                bad = h
                break
              }
              continue
            }
            bad = h
            break
          }
          if bad < 0 {
            continue
          }
        }
        if !side.margins.is_empty() && !side.axes.any(fn(k) { locked[k] >= 0 }) {
          let cut = match
            side.separator(pending, upper.exact, n, budget, spent) {
            Err(e) => return Err(e)
            Ok(None) => continue
            Ok(Some(v)) => v
          }
          if hull[g] || side.mandatory {
            matrix.push(cut)
            rhs.push(zero)
            repeat = true
            break
          }
          let split = hull.copy()
          split[g] = true
          match search(matrix + [cut], rhs + [zero], locked, split) {
            Err(e) => return Err(e)
            Ok(_) => ()
          }
        }
        let k = side.axes[bad]
        if locked[k] >= 0 {
          return Err(Numerical("inconsistent whole reading"))
        }
        for choice in 0..<2 {
          let fixed = locked.copy()
          fixed[k] = choice
          let cut = Array::make(size, zero)
          for i, v in side.fees[bad][choice] {
            cut[i] = v
          }
          cut[n + k] = precise(-1.0)
          let next = matrix + [cut]
          let bounds = rhs + [zero]
          if choice == 1 && pending[k].forbidden is Some(mask) {
            next.push(mask + Array::make(size - mask.length(), zero))
            bounds.push(zero)
          }
          match search(next, bounds, fixed, hull) {
            Err(e) => return Err(e)
            Ok(_) => ()
          }
        }
        return Ok(())
      }
      if repeat {
        continue
      }
      winner = Some({
        ..upper,
        exact: Array::makei(n, fn(i) { upper.exact[i] }),
        values: Array::makei(n, fn(i) { upper.values[i] }),
      })
      break
    }
    Ok(())
  }
  match
    search(
      master,
      b.copy(),
      Array::make(pending.length(), -1),
      Array::make(sides.length(), false),
    ) {
    Err(e) => Err(e)
    Ok(_) =>
      match winner {
        Some(v) => Ok({ ..v, iterations: spent[0], })
        None => Err(Infeasible)
      }
  }
}
