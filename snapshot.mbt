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
// Bound nesting and numeric tokens *before* conversion, including nested
// panels. A very large exponent can otherwise saturate before its fractional
// digits are subtracted. Quoted strings are never numbers or containers.
fn json_depth_bounded(text : String, limit : Int32) -> Bool {
  let mut depth = 0
  let mut number_length = 0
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
      continue
    }
    if (ch >= '0' && ch <= '9') ||
      ch == '-' ||
      ch == '+' ||
      ch == '.' ||
      ch == 'e' ||
      ch == 'E' {
      number_length = number_length + 1
      if number_length > 8192 {
        return false
      }
      continue
    }
    number_length = 0
    if ch == '"' {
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
    return Err(
      Invalid("invalid JSON structure, depth > 8 or number longer than 8192"),
    )
  }
  Ok(
    @json.parse(text[:], reject_duplicate_keys=true, preserve_number_repr=true),
  ) catch {
    _ => Err(Invalid("invalid, duplicate-key or overnested JSON"))
  }
}

///|
// Syntax is already checked by the JSON parser. Keep just the information
// needed to compare a decimal token with powers of ten, without converting
// a tiny nonzero fraction to zero or rounding a value above 1 down to 1.
priv struct DecimalShape {
  negative : Bool
  zero : Bool
  order : Int32
  power_of_ten : Bool
  integral : Bool
}

///|
fn decimal_shape(text : String) -> DecimalShape {
  let mut fractional = 0
  let mut after_point = false
  let mut digits = 0
  let mut trailing = 0
  let mut leading_one = false
  let mut in_exponent = false
  let mut negative_exp = false
  let mut exponent = 0
  for ch in text {
    if in_exponent {
      if ch == '-' {
        negative_exp = true
      } else if ch != '+' {
        // The token length bounds the possible number of cancelling digits.
        exponent = (exponent * 10 + (ch.to_int() - '0'.to_int())).min(
          text.length() + 32,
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
      if digits > 0 || ch != '0' {
        if digits == 0 {
          leading_one = ch == '1'
        }
        digits = digits + 1
        trailing = if ch == '0' { trailing + 1 } else { 0 }
      }
    }
  }
  let shift = (if negative_exp { -exponent } else { exponent }) - fractional
  {
    negative: text.has_prefix("-"),
    zero: digits == 0,
    order: shift + digits - 1,
    power_of_ten: leading_one && trailing == digits - 1,
    integral: digits == 0 || shift + trailing >= 0,
  }
}

///|
fn exact_integer_token(repr : String?) -> Bool {
  guard repr is Some(text) else { return false }
  decimal_shape(text).integral
}

///|
// Text input has a decimal range contract. Check the token before trusting
// a binary64 value which may have rounded in from outside the interval.
fn measurement(value : Json) -> Result[Double, DeaError] {
  guard value is Number(v, repr~) && repr is Some(token) else {
    return Err(Invalid("expected a numeric measurement"))
  }
  let d = decimal_shape(token)
  if !finite(v) ||
    d.negative ||
    d.zero ||
    d.order < -9 ||
    d.order > 9 ||
    (d.order == 9 && !d.power_of_ten) {
    return Err(Invalid("data must lie in [1.0e-9,1.0e9]"))
  }
  Ok(v)
}

///|
fn measurement_matrix(value : Json) -> Result[Array[Array[Double]], DeaError] {
  guard value is Array(rows) && rows.length() <= 128 else {
    return Err(Invalid("expected a matrix of at most 128 rows"))
  }
  let matrix = []
  for row in rows {
    guard row is Array(items) && items.length() <= 16 else {
      return Err(Invalid("expected a row of at most 16 measurements"))
    }
    let values = []
    for item in items {
      match measurement(item) {
        Err(e) => return Err(e)
        Ok(v) => values.push(v)
      }
    }
    matrix.push(values)
  }
  Ok(matrix)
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
  let inputs = match measurement_matrix(obj["inputs"]) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let outputs = match measurement_matrix(obj["outputs"]) {
    Ok(v) => v
    Err(e) => return Err(e)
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
