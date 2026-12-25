///|
pub fn DeaError::code(self : DeaError) -> String {
  match self {
    Invalid(_) => "invalid"
    Infeasible => "infeasible"
    Unbounded => "unbounded"
    IterationLimit => "iteration_limit"
    Numerical(_) => "numerical"
  }
}

///|
pub fn DeaError::to_json(self : DeaError) -> Json {
  let message = match self {
    Invalid(s) | Numerical(s) => s
    Infeasible => "reference technology is infeasible"
    Unbounded => "model is unbounded"
    IterationLimit => "iteration budget exhausted"
  }
  Json::object({
    "status": Json::string("error"),
    "code": Json::string(self.code()),
    "message": Json::string(message),
  })
}

///|
pub fn RadialResult::to_json(self : RadialResult) -> Json {
  Json::object({
    "status": Json::string("ok"),
    "unit": Json::string(self.unit),
    "factor": Json::number(self.factor),
    "weights": Json(self.weights),
    "reference_names": Json(self.reference_names),
    "projected_inputs": Json(self.projected_inputs),
    "projected_outputs": Json(self.projected_outputs),
    "input_slacks": Json(self.input_slacks),
    "output_slacks": Json(self.output_slacks),
    "residual": Json::number(self.residual),
    "iterations": Json(self.iterations),
  })
}

///|
pub struct ScoreRow {
  unit : String
  score : Double
  factor : Double
  rank : Int32
}

///|
pub struct ScoreSummary {
  rows : Array[ScoreRow]
  failures : Int32
  mean : Double?
  minimum : Double?
  maximum : Double?
}

///|
/// Order successful scores descending; equal scores within tolerance share competition rank.
/// Input scores equal theta; output scores equal 1/phi, including cross-reference scores >1.
pub fn summarize(
  results : Array[Result[RadialResult, DeaError]],
  output~ : Bool = false,
) -> Result[ScoreSummary, DeaError] {
  if results.length() == 0 || results.length() > 128 {
    return Err(Invalid("summary needs 1..128 results"))
  }
  let rows : Array[ScoreRow] = []
  let mut failures = 0
  // Sum the reported binary scores exactly. Even three copies of 0.1
  // otherwise have a rounded mean above the maximum.
  let mut total = precise(0.0)
  for result in results {
    match result {
      Err(_) => failures = failures + 1
      Ok(v) => {
        if !finite(v.factor) || v.factor <= 0.0 {
          return Err(Numerical("summary received nonpositive factor"))
        }
        let score = if output { 1.0 / v.factor } else { v.factor }
        if !finite(score) {
          return Err(Numerical("summary score overflow"))
        }
        rows.push({ unit: v.unit, score, factor: v.factor, rank: 0, })
        total = total.add(precise(score))
      }
    }
  }
  if rows.length() == 0 {
    return Ok({ rows, failures, mean: None, minimum: None, maximum: None, })
  }
  // Group by the highest score in each tie, not by adjacent differences.
  // Keep the original evaluation index: near-ties must also retain input order.
  let order = Array::makei(rows.length(), fn(i) { i })
  order.sort_by(fn(i, j) { rows[j].score.compare(rows[i].score) })
  let maximum = rows[order[0]].score
  let minimum = rows[order[order.length() - 1]].score
  let mut rank = 1
  let mut anchor = maximum
  for position, i in order {
    if (rows[i].score - anchor).abs() > 1.0e-7 * (1.0 + anchor.abs()) {
      rank = position + 1
      anchor = rows[i].score
    }
    rows[i] = { ..rows[i], rank, }
  }
  order.sort_by(fn(i, j) {
    if rows[i].rank == rows[j].rank {
      i - j
    } else {
      rows[i].rank - rows[j].rank
    }
  })
  Ok({
    rows: order.map(fn(i) { rows[i] }),
    failures,
    mean: Some(total.div(precise(rows.length().to_double())).value()),
    minimum: Some(minimum),
    maximum: Some(maximum),
  })
}

///|
pub fn ScoreSummary::to_json(self : ScoreSummary) -> Json {
  let rows = self.rows.map(fn(r) {
    Json::object({
      "unit": Json::string(r.unit),
      "rank": Json(r.rank),
      "score": Json::number(r.score),
      "factor": Json::number(r.factor),
    })
  })
  let statistic = fn(value : Double?) {
    match value {
      Some(v) => Json::number(v)
      None => Json::null()
    }
  }
  Json::object({
    "rows": Json::array(rows),
    "failures": Json(self.failures),
    "mean": statistic(self.mean),
    "minimum": statistic(self.minimum),
    "maximum": statistic(self.maximum),
  })
}

///|
/// Report serializes every row status; an all-failed run has null, never zero, statistics.
pub fn benchmark_report(
  data : Dataset,
  reference : Dataset,
  returns : Returns,
  output~ : Bool = false,
  refine~ : Bool = true,
  budget~ : Int32 = 10000,
) -> Result[Json, DeaError] {
  let results = evaluate(data, reference, returns, output~, refine~, budget~)
  let summary = match summarize(results, output~) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let rows = results.map(fn(r) {
    match r {
      Ok(v) => v.to_json()
      Err(e) => e.to_json()
    }
  })
  let technology = match returns {
    CRS => "CRS"
    VRS => "VRS"
    NIRS => "NIRS"
    NDRS => "NDRS"
  }
  Ok(
    Json::object({
      "schema": Json::number(1.0),
      "orientation": Json::string(if output { "output" } else { "input" }),
      "returns": Json::string(technology),
      "summary": summary.to_json(),
      "results": Json::array(rows),
    }),
  )
}
