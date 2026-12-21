///|
test "request dispatch validates operation fields and executes every operation" {
  let table = read_csv("unit,input:x,output:y\nA,1,1\nB,2,1").unwrap()
  for
    op in [
      "radial", "additive", "directional", "super", "scale", "productivity",
    ] {
    let request = {
      "schema": Json(1),
      "operation": Json(op),
      "data": table.to_json(),
      "unit": Json(1),
    }
    if op == "directional" {
      request["gx"] = Json([1.0])
      request["gy"] = Json([0.0])
    }
    if op == "productivity" {
      request["after"] = table.to_json()
    }
    assert_true(execute_request(Json::object(request).stringify()) is Ok(_))
  }
  let base = {
    "schema": Json(1),
    "operation": Json("benchmark"),
    "data": table.to_json(),
  }
  assert_true(execute_request(Json::object(base).stringify()) is Ok(_))
  base["unit"] = Json(0)
  assert_true(execute_request(Json::object(base).stringify()) is Err(_))
  base["operation"] = Json("radial")
  base["unit"] = Json(0.5)
  assert_true(execute_request(Json::object(base).stringify()) is Err(_))
  base["unit"] = Json(0)
  base["budget"] = Json(-1)
  assert_true(execute_request(Json::object(base).stringify()) is Err(_))
  assert_true(respond("{}").contains("invalid"))
}

///|
test "discrete JSON fields reject decimal rounding and underflow without banning integral exponents" {
  let panel = read_csv("unit,input:x,output:y\nA,1,1\nB,2,1")
    .unwrap()
    .to_json()
    .stringify()
  let request = fn(version : String, row : String, budget : String) {
    "{\"schema\":\{version},\"operation\":\"radial\",\"data\":\{panel},\"unit\":\{row},\"budget\":\{budget}}"
  }
  for
    token in [
      "1.000000000000000001", "0.999999999999999999", "1e-400", "-1e-400", "1e-99999999999999999",
    ] {
    assert_true(
      execute_request(request("1", token, "10000")) is Err(Invalid(_)),
    )
    assert_true(execute_request(request("1", "1", token)) is Err(Invalid(_)))
    assert_true(
      execute_request(request(token, "1", "10000")) is Err(Invalid(_)),
    )
  }
  assert_true(
    execute_request(request("1", "1", "10000.0000000000001")) is Err(Invalid(_)),
  )
  for token in ["1", "1.00", "10.00e-1", "0.001E+3", "1000e-3", "0e-800", "-0"] {
    assert_true(execute_request(request("1e0", token, "1e4")) is Ok(_))
  }
}
