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

///|
test "directional JSON checks original decimals before narrowing to binary64" {
  let panel = read_csv("unit,input:x,output:y\nA,1,1\nB,2,1")
    .unwrap()
    .to_json()
    .stringify()
  let query = fn(x : String, y : String) {
    execute_request(
      "{\"schema\":1,\"operation\":\"directional\",\"data\":\{panel},\"unit\":1,\"returns\":\"VRS\",\"gx\":[\{x}],\"gy\":[\{y}]}",
    )
  }
  for
    token in [
      "-1e-999", "1e-324", "1e-999", "1e-323", "1e-9", "9.99999999999999999999e-9",
      "1.00000000000000000001", "100000000000000000001e-20",
    ] {
    assert_true(query("1", token) is Err(Invalid(_)))
    assert_true(query(token, "1") is Err(Invalid(_)))
  }
  for
    token in [
      "0", "-0.00", "0e-999", "1e-8", "0.99999999999999999999", "1.00", "10e-1",
      "0.1E1",
    ] {
    assert_true(query("1", token) is Ok(_))
    assert_true(query(token, "1") is Ok(_))
  }
}

///|
test "strict integration compares both ordered header lists, not just dimensions" {
  let first = read_csv(
      "unit,input:work,input:area,input:cost,output:y\nA,1,10,100,1",
    )
    .unwrap()
    .to_json()
  for
    csv in [
      "unit,input:area,input:cost,input:work,output:y\nA,10,100,1,1", "unit,input:work,input:area,input:cost,output:other\nA,1,10,100,1",
    ] {
    let changed = read_csv(csv).unwrap().to_json()
    for op in ["productivity", "radial", "additive", "benchmark", "directional"] {
      let req = { "schema": Json(1), "operation": Json(op), "data": first }
      if op != "benchmark" {
        req["unit"] = Json(0)
      }
      if op == "directional" {
        req["gx"] = Json([1, 1, 1])
        req["gy"] = Json([0])
      }
      let field = if op == "productivity" { "after" } else { "reference" }
      req[field] = changed
      assert_true(
        execute_request(Json::object(req).stringify()) is Err(Invalid(_)),
      )
      req[field] = first
      assert_true(execute_request(Json::object(req).stringify()) is Ok(_))
    }
  }
}
