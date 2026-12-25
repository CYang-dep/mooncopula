///|
/// Grid discrepancy is descriptive; no uncalibrated goodness-of-fit p-value.
pub struct GridDiagnostic {
  points : Int32
  maximum_absolute : Double
  root_mean_square : Double
  sample_scaled_mean_square : Double
}

///|
/// Compare an analytic CDF with a step empirical CDF at caller-chosen points.
/// The finite sample statistic depends on the chosen grid and rank policy.
pub fn Copula::grid_diagnostic(
  self : Copula,
  data : Array[Pair],
  grid : Array[Pair],
) -> GridDiagnostic raise CopulaError {
  let empirical = EmpiricalCopula::new(data)
  validate_pairs(grid, 1)
  let mut maximum = 0.0
  let mut squares = 0.0
  for point in grid {
    let residual = empirical.cdf(point.x, point.y) - self.cdf(point.x, point.y)
    // Keep the sum of squares relative to the largest residual seen so
    // far: squaring a tiny but representable residual may give zero.
    let a = residual.abs()
    if a > maximum {
      let ratio = maximum / a
      squares = 1.0 + squares * ratio * ratio
      maximum = a
    } else if a > 0.0 {
      let ratio = a / maximum
      squares = squares + ratio * ratio
    }
  }
  let mean_square = squares / grid.length().to_double()
  {
    points: grid.length(),
    maximum_absolute: maximum,
    root_mean_square: maximum * mean_square.sqrt(),
    sample_scaled_mean_square: data.length().to_double() *
    mean_square *
    maximum *
    maximum,
  }
}

///|
/// Interior rectangular grid; limits bound both memory and diagnostic work.
pub fn probability_grid(divisions : Int32) -> Array[Pair] raise CopulaError {
  if divisions < 2 || divisions > 64 {
    raise BudgetExceeded("grid divisions must be in [2,64]")
  }
  let result : Array[Pair] = []
  let denominator = divisions.to_double()
  for i in 1..<divisions {
    for j in 1..<divisions {
      result.push({
        x: i.to_double() / denominator,
        y: j.to_double() / denominator,
      })
    }
  }
  result
}

///|
/// Univariate descriptive uniformity statistics, without a significance claim.
pub struct UniformDiagnostic {
  count : Int32
  mean : Double
  variance : Double
  ks_distance : Double
  cramer_von_mises : Double
}

///|
/// Finite-sample empirical-vs-uniform KS and Cramer-von Mises statistics.
/// Variance uses n, not n-1. Inputs may include exact endpoints.
pub fn uniform_diagnostic(
  values : Array[Double],
) -> UniformDiagnostic raise CopulaError {
  if values.length() < 2 || values.length() > 4096 {
    raise BudgetExceeded("uniform diagnostic needs 2 to 4096 values")
  }
  for value in values {
    probability(value, "diagnostic value")
  }
  let sorted = values.copy()
  sorted.sort()
  let n = values.length().to_double()
  let (mean, sd) = centered_moments(sorted, 0)
  let mut ks = 0.0
  let mut cvm = 1.0 / (12.0 * n)
  for i in 0..<sorted.length() {
    let x = sorted[i]
    ks = ks.max((i + 1).to_double() / n - x).max(x - i.to_double() / n)
    let residual = x - (2.0 * i.to_double() + 1.0) / (2.0 * n)
    cvm = cvm + residual * residual
  }
  {
    count: values.length(),
    mean,
    variance: sd * sd,
    ks_distance: ks,
    cramer_von_mises: cvm,
  }
}

///|
/// Residual marginal diagnostics and remaining rank correlation.
pub struct RosenblattDiagnostic {
  first : UniformDiagnostic
  second : UniformDiagnostic
  residual_spearman : Double
}

///|
/// Transform observations then diagnose both marginal uniformity and dependence.
/// Parameters fitted on the same data invalidate ordinary null p-values;
/// this API intentionally returns descriptive statistics only.
pub fn Copula::residual_diagnostic(
  self : Copula,
  data : Array[Pair],
) -> RosenblattDiagnostic raise CopulaError {
  let transformed = self.rosenblatt(data)
  {
    first: uniform_diagnostic(transformed.map(fn(p) { p.x })),
    second: uniform_diagnostic(transformed.map(fn(p) { p.y })),
    residual_spearman: spearman(transformed),
  }
}

///|
/// A shift preserves adjacent floats; scaling before squaring keeps tiny
/// spreads nonzero. For mixed signs, shifting by the minimum could overflow.
/// Callers supply sorted, validated samples with n >= 2 and ddof=0 or 1.
fn centered_moments(
  sorted : Array[Double],
  ddof : Int32,
) -> (Double, Double) raise CopulaError {
  let n = sorted.length()
  let a = sorted[0]
  let b = sorted[n - 1]
  if a == b {
    return (a, 0.0)
  }
  let origin = if a >= 0.0 { a } else if b <= 0.0 { b } else { 0.0 }
  let scale = (a - origin).abs().max((b - origin).abs())
  let mut sum = 0.0
  let mut compensation = 0.0
  for x in sorted {
    let term = (x - origin) / scale
    let next = sum + term
    let err = if sum.abs() >= term.abs() {
      sum - next + term
    } else {
      term - next + sum
    }
    compensation = compensation + err
    sum = next
  }
  let center = (sum + compensation) / n.to_double()
  let mut squares = 0.0
  let mut correction = 0.0
  for x in sorted {
    let delta = (x - origin) / scale - center
    let add = delta * delta - correction
    let next = squares + add
    correction = next - squares - add
    squares = next
  }
  let sd = scale * (squares / (n - ddof).to_double()).sqrt()
  if sd.is_inf() {
    raise NumericalFailure("standard deviation overflow")
  }
  let mean = if a < 0.0 && b > 0.0 {
    mixed_mean(sorted, scale * center)
  } else {
    origin + scale * center
  }
  (mean, sd)
}

///|
/// Scaling each term before adding can destroy the residual of opposite
/// large observations. Add in original units, taking the opposite sign
/// first. If the total itself exceeds binary64, use the scaled mean.
fn mixed_mean(sorted : Array[Double], fallback : Double) -> Double {
  let mut i = 0
  let mut j = sorted.length() - 1
  let mut sum = 0.0
  let mut low = 0.0
  while i <= j {
    let term = if sum > 0.0 {
      i += 1
      sorted[i - 1]
    } else {
      j -= 1
      sorted[j + 1]
    }
    let next = sum + term
    if next.is_inf() {
      return fallback
    }
    low = low +
      (if sum.abs() >= term.abs() {
        sum - next + term
      } else {
        term - next + sum
      })
    sum = next
  }
  if (sum + low).is_inf() {
    fallback
  } else {
    (sum + low) / sorted.length().to_double()
  }
}
