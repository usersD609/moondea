///|
fn json_object(
  value : Json,
  allowed : Array[String],
  required : Array[String],
) -> Result[Map[String, Json], DeaError] {
  let obj = match value {
    Object(v) => v
    _ => return Err(Invalid("expected JSON object"))
  }
  for key, _ in obj {
    let mut known = false
    for name in allowed {
      if name == key {
        known = true
      }
    }
    if !known {
      return Err(Invalid("unknown JSON field: " + key))
    }
  }
  for key in required {
    if !obj.contains(key) {
      return Err(Invalid("missing JSON field: " + key))
    }
  }
  Ok(obj)
}

///|
// Bound container depth before parsing without relying on the deprecated
// core parser depth argument. Brackets inside JSON strings are not containers.
fn json_depth_bounded(text : String, limit : Int32) -> Bool {
  let mut depth = 0
  let mut quoted = false
  let mut escaped = false
  for ch in text {
    if quoted {
      if escaped {
        escaped = false
      } else if ch == '\\' {
        escaped = true
      } else if ch == '"' {
        quoted = false
      }
    } else if ch == '"' {
      quoted = true
    } else if ch == '[' || ch == '{' {
      depth = depth + 1
      if depth > limit {
        return false
      }
    } else if ch == ']' || ch == '}' {
      depth = depth - 1
      if depth < 0 {
        return false
      }
    }
  }
  depth == 0 && !quoted
}

///|
fn parse_json_document(text : String) -> Result[Json, DeaError] {
  if text.length() == 0 || text.length() > 262144 {
    return Err(Invalid("JSON size must be 1..262144 code units"))
  }
  if !json_depth_bounded(text, 8) {
    return Err(Invalid("invalid, duplicate-key or overnested JSON"))
  }
  Ok(
    @json.parse(text[:], reject_duplicate_keys=true, preserve_number_repr=true),
  ) catch {
    _ => Err(Invalid("invalid, duplicate-key or overnested JSON"))
  }
}

///|
// The JSON parser already validates syntax. For discrete control fields a
// binary64 conversion alone can round a fraction to an integer or to zero.
// Count the decimal places not cancelled by trailing zeros and the exponent.
fn exact_integer_token(repr : String?) -> Bool {
  guard repr is Some(text) else { return false }
  let mut after_point = false
  let mut fractional = 0
  let mut trailing = 0
  let mut nonzero = false
  let mut in_exponent = false
  let mut negative_exp = false
  let mut exponent = 0
  for ch in text {
    if in_exponent {
      if ch == '-' {
        negative_exp = true
      } else if ch != '+' {
        // Larger exponents cannot change the decision for this bounded token.
        exponent = (exponent * 10 + (ch.to_int() - '0'.to_int())).min(
          text.length() + 1,
        )
      }
    } else if ch == 'e' || ch == 'E' {
      in_exponent = true
    } else if ch == '.' {
      after_point = true
    } else if ch != '-' {
      if after_point {
        fractional = fractional + 1
      }
      if ch == '0' {
        trailing = trailing + 1
      } else {
        nonzero = true
        trailing = 0
      }
    }
  }
  !nonzero ||
  (if negative_exp { -exponent } else { exponent }) >= fractional - trailing
}

///|
fn decode_table(value : Json) -> Result[PanelTable, DeaError] {
  let fields = [
    "schema", "names", "inputs", "outputs", "input_names", "output_names",
  ]
  let obj = match json_object(value, fields, fields) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  match obj["schema"] {
    Number(v, repr~) if v == 1.0 && exact_integer_token(repr) => ()
    _ => return Err(Invalid("unsupported panel schema"))
  }
  let names : Array[String] = @json.from_json(obj["names"]) catch {
    _ => return Err(Invalid("names must be strings"))
  }
  let inputs : Array[Array[Double]] = @json.from_json(obj["inputs"]) catch {
    _ => return Err(Invalid("inputs must be a numeric matrix"))
  }
  let outputs : Array[Array[Double]] = @json.from_json(obj["outputs"]) catch {
    _ => return Err(Invalid("outputs must be a numeric matrix"))
  }
  let input_names : Array[String] = @json.from_json(obj["input_names"]) catch {
    _ => return Err(Invalid("input_names must be strings"))
  }
  let output_names : Array[String] = @json.from_json(obj["output_names"]) catch {
    _ => return Err(Invalid("output_names must be strings"))
  }
  let data = match Dataset::new(names, inputs, outputs) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  PanelTable::new(data, input_names, output_names)
}

///|
/// Versioned, strict snapshot preserving names, variable headers and original units.
pub fn read_json(text : String) -> Result[PanelTable, DeaError] {
  let value = match parse_json_document(text) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  decode_table(value)
}

///|
pub fn PanelTable::to_json(self : PanelTable) -> Json {
  Json::object({
    "schema": Json::number(1.0),
    "names": Json(self.panel.labels),
    "inputs": Json(self.panel.xs),
    "outputs": Json(self.panel.ys),
    "input_names": Json(self.input_headers),
    "output_names": Json(self.output_headers),
  })
}
