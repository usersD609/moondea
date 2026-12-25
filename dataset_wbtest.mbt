///|
test "dataset snapshots and row selection" {
  let x = [[2.0], [4.0]]
  let d = Dataset::new(["A", "B"], x, [[1.0], [1.0]]).unwrap()
  x[0][0] = 99.0
  assert_eq(d.inputs()[0][0], 2.0)
  let out = d.inputs()
  out[0][0] = 88.0
  assert_eq(d.inputs()[0][0], 2.0)
  assert_eq(d.select([1]).unwrap().names(), ["B"])
  assert_true(d.select([0, 0]) is Err(_))
}

///|
test "empty or Unicode whitespace-only names are invalid without trimming actual labels" {
  for space in ["", "\u00A0", "\u2003", "\u3000", " \t\u202F\n"] {
    assert_true(Dataset::new([space], [[1.0]], [[1.0]]) is Err(Invalid(_)))
    let d = Dataset::new([space + "A" + space], [[1.0]], [[1.0]]).unwrap()
    assert_eq(d.names(), [space + "A" + space])
    assert_true(PanelTable::new(d, [space], ["y"]) is Err(Invalid(_)))
    assert_true(PanelTable::new(d, ["x"], [space]) is Err(Invalid(_)))
  }
}

///|
test "dataset refuses malformed values and dimensions" {
  assert_true(Dataset::new([" \t "], [[1.0]], [[1.0]]) is Err(Invalid(_)))
  assert_true(read_csv("unit,input:x,output:y\n\"  \",1,1") is Err(Invalid(_)))
  let padded = read_csv("unit,input:x,output:y\n\" A \",1,1").unwrap()
  assert_eq(padded.dataset().names(), [" A "])
  let blank = padded.to_json().stringify().replace_all(old=" A ", new="   ")
  assert_true(read_json(blank) is Err(Invalid(_)))
  assert_true(Dataset::new([], [], []) is Err(_))
  assert_true(Dataset::new(["A"], [[0.0]], [[1.0]]) is Err(_))
  assert_true(
    Dataset::new(["A", "A"], [[1.0], [2.0]], [[1.0], [1.0]]) is Err(_),
  )
  assert_true(
    Dataset::new(["A", "B"], [[1.0], [2.0, 3.0]], [[1.0], [1.0]]) is Err(_),
  )
  assert_true(Dataset::new(["A"], [[1.0 / 0.0]], [[1.0]]) is Err(_))
}
