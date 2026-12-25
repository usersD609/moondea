///|
test "versioned JSON snapshots preserve exact arrays headers and row identities" {
  let t = read_csv("unit,input:成本,output:服务\nA,2,1\nB,4,1").unwrap()
  let r = read_json(t.to_json().stringify()).unwrap()
  assert_eq(r.dataset().inputs(), t.dataset().inputs())
  assert_eq(r.input_names(), t.input_names())
  assert_eq(r.to_csv(), t.to_csv())
}

///|
test "JSON rejects duplicate keys unknown fields wrong types and future schema" {
  let base = read_csv("unit,input:x,output:y\nA,1,1").unwrap().to_json()
  let obj = match base {
    Object(o) => o
    _ => abort("expected object")
  }
  obj["extra"] = Json::null()
  assert_true(read_json(Json::object(obj).stringify()) is Err(_))
  obj.remove("extra") |> ignore
  obj["schema"] = Json::number(2.0)
  assert_true(read_json(Json::object(obj).stringify()) is Err(_))
  assert_true(read_json("{\"schema\":1,\"schema\":1}") is Err(_))
  assert_true(read_json("null") is Err(_))
  assert_true(read_json("[[[[[[[[[0]]]]]]]]]") is Err(_))
}

///|
test "JSON depth guard preserves eight levels and ignores escaped string brackets" {
  assert_true(parse_json_document("[[[[[[[[0]]]]]]]]") is Ok(_))
  assert_true(parse_json_document("[[[[[[[[[0]]]]]]]]]") is Err(_))
  assert_true(parse_json_document("{\"name\":\"[[[[[[[[[[\\\"{{\"}") is Ok(_))
  assert_true(parse_json_document("{\"name\":\"a\\\\\",\"x\":[]}") is Ok(_))
  assert_true(parse_json_document("{\"x\":[],\"x\":0}") is Err(_))
  assert_true(json_depth_bounded("[]]", 8) == false)
  assert_true(numeric_cell("[[[[[[[[[[0]]]]]]]]]]") is Err(_))
}

///|
test "snapshot schema validates the exact JSON number before decoding" {
  let snap = fn(version : String) {
    "{\"schema\":\{version},\"names\":[\"A\"],\"inputs\":[[1]],\"outputs\":[[2]],\"input_names\":[\"x\"],\"output_names\":[\"y\"]}"
  }
  assert_true(read_json(snap("1.00000000000000001")) is Err(Invalid(_)))
  assert_true(read_json(snap("10e-1")) is Ok(_))
}

///|
test "text measurements cannot round into the accepted decimal interval" {
  let snap = fn(x : String, y : String) {
    "{\"schema\":1,\"names\":[\"A\"],\"inputs\":[[\{x}]],\"outputs\":[[\{y}]],\"input_names\":[\"x\"],\"output_names\":[\"y\"]}"
  }
  for
    token in [
      "1000000000.00000000001", "9.999999999999999999999e-10", "1.000000000000000000001e9",
    ] {
    assert_true(read_json(snap(token, "1")) is Err(Invalid(_)))
    assert_true(read_json(snap("1", token)) is Err(Invalid(_)))
    let table = snap("1", token)
    assert_true(
      execute_request(
        "{\"schema\":1,\"operation\":\"radial\",\"unit\":0,\"data\":\{table}}",
      )
      is Err(Invalid(_)),
    )
  }
  assert_true(read_json(snap("0.1e10", "1000E-12")) is Ok(_))
  assert_true(
    read_json(snap("9.999999999999999999999e8", "1.000000000000000000001e-9"))
    is Ok(_),
  )
}
