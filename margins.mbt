///|
/// Owned sorted finite empirical margin. No parametric extrapolation.
struct EmpiricalMargin {
  sorted : Array[Double]
}

///|
pub fn EmpiricalMargin::new(
  values : Array[Double],
) -> EmpiricalMargin raise CopulaError {
  if values.length() < 2 {
    raise InvalidInput("margin requires at least two observations")
  }
  if values.length() > 4096 {
    raise BudgetExceeded("margin exceeds 4096 observations")
  }
  for x in values {
    finite(x, "margin observation")
  }
  let sorted = values.copy()
  sorted.sort()
  { sorted, }
}

///|
pub fn EmpiricalMargin::size(self : EmpiricalMargin) -> Int32 {
  self.sorted.length()
}

///|
/// Empirical CDF with upper-bound binary search; ties use <=.
pub fn EmpiricalMargin::cdf(
  self : EmpiricalMargin,
  x : Double,
) -> Double raise CopulaError {
  finite(x, "margin query")
  let mut lo = 0
  let mut hi = self.sorted.length()
  while lo < hi {
    let mid = lo + (hi - lo) / 2
    if self.sorted[mid] <= x {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo.to_double() / self.sorted.length().to_double()
}

///|
/// Left-continuous generalized inverse: x[ceil(n*p)-1], p=0 -> minimum.
/// Returning an observed value avoids imposing interpolation on discrete margins.
pub fn EmpiricalMargin::quantile(
  self : EmpiricalMargin,
  p : Double,
) -> Double raise CopulaError {
  probability(p, "margin probability")
  // Compare the same rounded k/n as cdf. Multiplying p back by n may
  // round just above an integer and skip the corresponding observation.
  let n = self.size()
  let mut lo = 1
  let mut hi = n
  while lo < hi {
    let k = (lo + hi) / 2
    if k.to_double() / n.to_double() < p {
      lo = k + 1
    } else {
      hi = k
    }
  }
  self.sorted[lo - 1]
}

///|
/// Linear order-statistic quantile (type 7), separate from the step inverse.
pub fn EmpiricalMargin::linear_quantile(
  self : EmpiricalMargin,
  p : Double,
) -> Double raise CopulaError {
  probability(p, "margin probability")
  let position = p * (self.sorted.length() - 1).to_double()
  let lower = position.floor().to_int()
  let upper = (lower + 1).min(self.sorted.length() - 1)
  let fraction = position - lower.to_double()
  if self.sorted[lower] == self.sorted[upper] {
    return self.sorted[lower]
  }
  let a = self.sorted[lower]
  let b = self.sorted[upper]
  // For like signs interpolate from the smaller magnitude. Each operation
  // is monotone in fraction, unlike a sum of two separately rounded weights.
  // With opposite signs the terms move together, and b-a could overflow.
  let value = if a >= 0.0 {
    a + (b - a) * fraction
  } else if b <= 0.0 {
    b - (b - a) * (1.0 - fraction)
  } else {
    (1.0 - fraction) * a + fraction * b
  }
  if value.is_nan() || value.is_inf() {
    raise NumericalFailure("quantile overflow")
  }
  if fraction == 0.0 {
    a
  } else {
    value.max(a).min(b)
  }
}

///|
/// Map simulated dependence uniforms back to observed marginal units.
pub fn restore_margins(
  data : Array[Pair],
  x_margin : EmpiricalMargin,
  y_margin : EmpiricalMargin,
) -> Array[Pair] raise CopulaError {
  validate_uniforms(data, 1)
  let result : Array[Pair] = []
  for point in data {
    result.push({
      x: x_margin.quantile(point.x),
      y: y_margin.quantile(point.y),
    })
  }
  result
}

///|
/// Exact numerator and denominator of a binary64 in (0,1). Even subnormal
/// values need at most 1074 fractional bits.
fn unit_fraction(x : Double) -> (@bigint.BigInt, @bigint.BigInt) {
  let bits = x.reinterpret_as_uint64()
  let exponent = (bits >> 52).to_int()
  let mantissa = bits & 0xfffffffffffffUL
  let one = @bigint.BigInt::from_int(1)
  if exponent == 0 {
    (@bigint.BigInt::from_uint64(mantissa), one << 1074)
  } else {
    (
      @bigint.BigInt::from_uint64(mantissa | 0x10000000000000UL),
      one << (1075 - exponent),
    )
  }
}

///|
/// Compare on the exact k/n grid, including the original coordinates
/// before reflection. A tie must stay on the lower empirical step.
fn clayton_step_below(c : Copula, p : Pair, k : Int32, n : Int32) -> Bool {
  let flip_x = c.rotation is R90 || c.rotation is R180
  let flip_y = c.rotation is R180 || c.rotation is R270
  let j = if flip_y { n - k } else { k }
  let (u, du) = unit_fraction(p.x)
  let (q, dq) = unit_fraction(p.y)
  let x = if flip_x { du - u } else { u }
  let y = if flip_y { dq - q } else { q }
  let j_int = @bigint.BigInt::from_int(j)
  let gap = @bigint.BigInt::from_int(n - j)
  let (left, right) = if c.theta == 1.0 {
    // H = (v / (v + u*(1-v)))^2, v = j/n.
    let a = j_int * du
    let b = a + x * gap
    (a * a * dq, y * b * b)
  } else {
    // theta = -1/2: H >= q iff sqrt(v) >= 1 - sqrt(z),
    // z = u*(1-q)^2. Squaring twice gives 4*z >= (1-v+z)^2.
    let z = x * (dq - y) * (dq - y)
    let dz = du * dq * dq
    let count = @bigint.BigInt::from_int(n)
    let b = gap * dz + z * count
    ((z << 2) * dz * count * count, b * b)
  }
  if flip_y {
    left > right
  } else {
    left < right
  }
}

///|
/// Full raw-units scenario workflow using input observations as empirical margins.
pub fn Copula::scenarios(
  self : Copula,
  raw : Array[Pair],
  uniforms : Array[Pair],
) -> Array[Pair] raise CopulaError {
  validate_pairs(raw, 2)
  let x_margin = EmpiricalMargin::new(raw.map(fn(p) { p.x }))
  let y_margin = EmpiricalMargin::new(raw.map(fn(p) { p.y }))
  // Invert the discrete conditional law directly. A continuous inverse can
  // have a tiny residual yet land on the wrong side of an empirical step.
  validate_uniforms(uniforms, 1)
  let n = y_margin.size()
  uniforms.map(fn(p) raise CopulaError {
    let mut lo = 1
    let mut hi = n
    while lo < hi {
      let k = (lo + hi) / 2
      let h = self.conditional(p.x, k.to_double() / n.to_double())
      // This guard only selects exact arithmetic, never fuzzy equality.
      // On the interior grid n <= 4096, even the square-root law near
      // its support edge can amplify grid rounding by O(n).
      let below = if self.family is Clayton &&
        (self.theta == 1.0 || self.theta == -0.5) &&
        (h - p.y).abs() <= 1.0e-9 {
        clayton_step_below(self, p, k, n)
      } else {
        h < p.y
      }
      if below {
        lo = k + 1
      } else {
        hi = k
      }
    }
    { x: x_margin.quantile(p.x), y: y_margin.sorted[lo - 1], }
  })
}
