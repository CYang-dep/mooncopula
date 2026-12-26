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
      let below = scenario_below(self, p, k, n, h)
      if below {
        lo = k + 1
      } else {
        hi = k
      }
    }
    { x: x_margin.quantile(p.x), y: y_margin.sorted[lo - 1], }
  })
}
