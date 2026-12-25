///|
// Internal rational scalars preserve the exact normalized LP coefficients through
// simplex pivots. Only the final public result is rounded to Double. This avoids
// treating near-parallel rows as redundant or weakening feasibility tolerances.
priv struct Precise {
  numerator : @bigint.BigInt
  denominator : @bigint.BigInt
}

///|
fn integer_gcd(a : @bigint.BigInt, b : @bigint.BigInt) -> @bigint.BigInt {
  let mut x = a.abs()
  let mut y = b.abs()
  while !y.is_zero() {
    let next = x % y
    x = y
    y = next
  }
  x
}

///|
fn rational(
  numerator : @bigint.BigInt,
  denominator : @bigint.BigInt,
) -> Precise {
  if numerator.is_zero() {
    return { numerator, denominator: @bigint.BigInt::from_int(1), }
  }
  let gcd = integer_gcd(numerator, denominator)
  let sign = if denominator.compare_int(0) < 0 { -1 } else { 1 }
  {
    numerator: numerator / gcd * @bigint.BigInt::from_int(sign),
    denominator: denominator / gcd * @bigint.BigInt::from_int(sign),
  }
}

///|
// Finite binary64 magnitude as an integer times a power of two.
fn binary_parts(x : Double) -> (Int64, Int32) {
  let bits = x.reinterpret_as_int64()
  let exponent = ((bits >> 52) & 0x7ffL).to_int()
  let fraction = bits & 0x000fffffffffffffL
  let mantissa = if exponent == 0 {
    fraction
  } else {
    fraction | 0x0010000000000000L
  }
  (mantissa, if exponent == 0 { -1074 } else { exponent - 1075 })
}

///|
fn precise(x : Double) -> Precise {
  let (mantissa, shift) = binary_parts(x)
  let numerator = @bigint.BigInt::from_int64(
    if x < 0.0 {
      -mantissa
    } else {
      mantissa
    },
  )
  let one = @bigint.BigInt::from_int(1)
  if shift >= 0 {
    rational(numerator << shift, one)
  } else {
    rational(numerator, one << -shift)
  }
}

///|
fn Precise::sign(self : Precise) -> Int32 {
  self.numerator.compare_int(0)
}

///|
fn Precise::abs(self : Precise) -> Precise {
  { numerator: self.numerator.abs(), denominator: self.denominator, }
}

///|
fn Precise::compare(self : Precise, other : Precise) -> Int32 {
  (self.numerator * other.denominator).compare(
    other.numerator * self.denominator,
  )
}

///|
fn Precise::value(self : Precise) -> Double {
  if self.sign() == 0 {
    return 0.0
  }
  // Determine the binade before dividing. Conversion of either operand to
  // Double (or truncation to a fixed number of guard bits) loses the tie.
  let a = self.numerator.abs()
  let b = self.denominator
  let k = a.bit_length() - b.bit_length()
  let lower = if k >= 0 {
    a.compare(b << k) < 0
  } else {
    (a << -k).compare(b) < 0
  }
  let exponent = (if lower { k - 1 } else { k }).max(-1022)
  let value = if exponent > 1023 {
    0x7ff0000000000000L.reinterpret_as_double()
  } else {
    // Subnormals share the minimum normal spacing. Compare the entire
    // remainder to half an ulp, then round just once (ties to even).
    let shift = 52 - exponent
    let num = if shift > 0 { a << shift } else { a }
    let den = if shift < 0 { b << -shift } else { b }
    let q = (num / den).to_int64()
    let cmp = ((num % den) << 1).compare(den)
    let significand = if cmp > 0 || (cmp == 0 && (q & 1L) != 0L) {
      q + 1L
    } else {
      q
    }
    // Include the implicit bit in the addition so a carry advances the exponent.
    (((exponent + 1022).to_int64() << 52) + significand).reinterpret_as_double()
  }
  if self.sign() < 0 {
    -value
  } else {
    value
  }
}

///|
fn Precise::valid(self : Precise) -> Bool {
  self.denominator.compare_int(0) > 0
}

///|
fn Precise::add(self : Precise, other : Precise) -> Precise {
  if self.sign() == 0 {
    return other
  }
  if other.sign() == 0 {
    return self
  }
  let common = integer_gcd(self.denominator, other.denominator)
  let left = other.denominator / common
  let right = self.denominator / common
  rational(
    self.numerator * left + other.numerator * right,
    self.denominator * left,
  )
}

///|
fn Precise::sub(self : Precise, other : Precise) -> Precise {
  self.add({ numerator: -other.numerator, denominator: other.denominator, })
}

///|
fn Precise::mul(self : Precise, other : Precise) -> Precise {
  if self.sign() == 0 || other.sign() == 0 {
    return precise(0.0)
  }
  let a = integer_gcd(self.numerator, other.denominator)
  let b = integer_gcd(other.numerator, self.denominator)
  {
    numerator: self.numerator / a * (other.numerator / b),
    denominator: self.denominator / b * (other.denominator / a),
  }
}

///|
fn Precise::div(self : Precise, other : Precise) -> Precise {
  self.mul(rational(other.denominator, other.numerator))
}

///|
fn Precise::neg(self : Precise) -> Precise {
  { numerator: -self.numerator, denominator: self.denominator, }
}

///|
fn slack_weight(p : Precise) -> Precise {
  { numerator: p.denominator, denominator: p.numerator, }
}

///|
// The SDK's shortest round-trip string is determined by this value alone.
// The significand fits in 17 digits but the denominator can exceed 10^22.
// Only called on validated, positive measurements, never on raw user text.
fn decimal_measurement(x : Double) -> Precise {
  if x == x.round() {
    return precise(x)
  }
  let mut digits = 0L
  let mut fraction = false
  let mut places = 0
  let mut exponent = 0
  let mut negative = false
  let mut after_e = false
  for ch in x.to_string() {
    match ch {
      '.' => fraction = true
      'e' | 'E' => after_e = true
      '-' => negative = true
      '+' => ()
      _ => {
        let digit = ch.to_int() - '0'.to_int()
        if after_e {
          exponent = exponent * 10 + digit
        } else {
          digits = 10L * digits + digit.to_int64()
          if fraction {
            places = places + 1
          }
        }
      }
    }
  }
  let shift = (if negative { -exponent } else { exponent }) - places
  let scale = @bigint.BigInt::from_int(10).pow(
    @bigint.BigInt::from_int(shift.abs()),
  )
  let ticks = @bigint.BigInt::from_int64(digits)
  if shift > 0 {
    rational(ticks * scale, @bigint.BigInt::from_int(1))
  } else {
    rational(ticks, scale)
  }
}
