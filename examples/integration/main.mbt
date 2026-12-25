///|
fn main {
  let table = @dea.read_csv("unit,input:cost,output:service\nA,1,1\nB,2,1").unwrap()
  let snapshot = table.to_json().stringify()
  let restored = @dea.read_json(snapshot).unwrap()
  let fields = {
    "schema": Json(1),
    "operation": Json("radial"),
    "data": restored.to_json(),
    "unit": Json(1),
    "returns": Json("VRS"),
    "orientation": Json("input"),
  }
  let response = @dea.execute_request(Json::object(fields).stringify()).unwrap()
  guard response is Object(result) &&
    result.get("unit") is Some(String("B")) &&
    result.get("factor") is Some(Number(0.5, ..)) else {
    abort("unexpected unit or input efficiency")
  }
  println("integration: CSV -> snapshot -> strict request -> JSON result")
  println(response.stringify())
  // Keep the valid panel and unit unchanged: only the schema is unsupported.
  fields["schema"] = Json(99)
  let future = Json::object(fields).stringify()
  match @dea.execute_request(future) {
    Err(Invalid("unsupported request schema")) => println(@dea.respond(future))
    _ => abort("expected an unsupported schema error")
  }
}
