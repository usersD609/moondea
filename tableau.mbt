///|
priv struct LinearSolution {
  values : Array[Double]
  objective : Double
  slack_objective : Double
  iterations : Int32
}

///|
priv struct Tableau {
  rows : Array[Array[Precise]]
  rhs : Array[Precise]
  basis : Array[Int32]
  columns : Int32
  artificial_start : Int32
  mut iterations : Int32
}

///|
fn Tableau::new(
  a : Array[Array[Precise]],
  b : Array[Precise],
  n : Int32,
) -> Tableau {
  let m = b.length()
  let mut extra = 0
  for x in b {
    if x.sign() < 0 {
      extra = extra + 1
    }
  }
  let columns = n + m + extra
  let rows = []
  let rhs = []
  let basis = []
  let mut art = n + m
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
  { rows, rhs, basis, columns, artificial_start: n + m, iterations: 0, }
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
    if entering < 0 {
      return Ok(())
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
          (candidate.compare(ratio) == 0 && self.basis[i] < self.basis[leaving]) {
          leaving = i
          ratio = candidate
        }
      }
    }
    if leaving < 0 {
      return Err(Unbounded)
    }
    match self.pivot(leaving, entering) {
      Err(e) => return Err(e)
      Ok(_) => ()
    }
  } nobreak {
    Ok(())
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
) -> Result[LinearSolution, DeaError] {
  let n = c.length()
  if n == 0 ||
    n > 192 ||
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
  let t = Tableau::new(a, b, n)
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
  let values = Array::make(n, 0.0)
  for i in 0..<t.rows.length() {
    if t.basis[i] < n {
      values[t.basis[i]] = t.rhs[i].value().max(0.0)
    }
  }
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
  if !slack_weights.is_empty() {
    let mut total = precise(0.0)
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
  Ok({ values, objective, slack_objective, iterations: t.iterations, })
}
