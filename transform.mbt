///|
/// Bounded inversion result exposes numerical residual instead of claiming exactness.
#derive(Debug)
pub struct Inversion {
  value : Double
  residual : Double
  iterations : Int32
}

///|
pub extend Inversion with @debug.Debug::{to_repr}

///|
/// Invert conditional CDF by monotone bisection (up to 80 iterations).
/// Endpoint q is supported, conditioning u remains strictly interior.
/// At a singular jump, open q maps to the atom with residual 1-q.
pub fn Copula::inverse_conditional(
  self : Copula,
  u : Double,
  q : Double,
  tolerance~ : Double = 1.0e-10,
  max_iterations~ : Int32 = 80,
) -> Inversion raise CopulaError {
  interior(u, "conditioning u")
  probability(q, "conditional quantile")
  finite(tolerance, "tolerance")
  if tolerance < 1.0e-13 || tolerance > 1.0e-3 {
    raise InvalidInput("tolerance must be in [1e-13,1e-3]")
  }
  if max_iterations < 1 || max_iterations > 80 {
    raise BudgetExceeded("inverse iterations must be in [1,80]")
  }
  if q == 0.0 ||
    q == 1.0 ||
    self.theta == 0.0 ||
    (self.family is Gumbel && self.theta == 1.0) {
    return { value: q, residual: 0.0, iterations: 0, }
  }
  if self.family is Clayton && self.theta == -1.0 {
    // The generalized inverse is the jump location, not the first midpoint
    // with a small residual. H(atom) = 1, so expose the full discrepancy.
    return {
      value: clayton_atom(self.rotation, u),
      residual: 1.0 - q,
      iterations: 0,
    }
  }
  let mut lo = 0.0
  let mut hi = 1.0
  let mut value = 0.5
  let mut residual = 1.0
  // Resolve small open probabilities relative to their tail. A flat
  // zero/one outside the support is not a successful inverse.
  let goal = tolerance.min(1.0e-8 * q.min(1.0 - q))
  let mut found_open = false
  let mut used = 0
  for i in 0..<max_iterations {
    let mid = (lo + hi) / 2.0
    if mid == lo || mid == hi {
      break
    }
    let actual = self.conditional(u, mid)
    let err = (actual - q).abs()
    let in_support = actual > 0.0 && actual < 1.0
    used = i + 1
    if (in_support && !found_open) ||
      (in_support == found_open && err < residual) {
      value = mid
      residual = err
      found_open = in_support
    }
    if in_support && err <= goal {
      break
    }
    if actual < q {
      lo = mid
    } else {
      hi = mid
    }
  }
  { value, residual, iterations: used, }
}

///|
/// Rosenblatt transform (u,v) -> (u,H(v|u)). Does not mutate input.
pub fn Copula::rosenblatt(
  self : Copula,
  data : Array[Pair],
) -> Array[Pair] raise CopulaError {
  validate_uniforms(data, 1)
  let result : Array[Pair] = []
  for point in data {
    result.push({ x: point.x, y: self.conditional(point.x, point.y), })
  }
  result
}

///|
/// Inverse Rosenblatt map. Input consists of caller-provided open-square uniforms.
/// Enforces residual <=1e-8; concentrated/extreme cases may fail explicitly.
pub fn Copula::simulate(
  self : Copula,
  uniforms : Array[Pair],
) -> Array[Pair] raise CopulaError {
  validate_uniforms(uniforms, 1)
  let result : Array[Pair] = []
  for point in uniforms {
    let inverse = self.inverse_conditional(point.x, point.y)
    let h = self.conditional(point.x, inverse.value)
    if h == 0.0 || h == 1.0 || inverse.residual > 1.0e-8 {
      raise NumericalFailure(
        "conditional inversion did not achieve residual tolerance",
      )
    }
    interior(inverse.value, "simulated v")
    result.push({ x: point.x, y: inverse.value, })
  }
  result
}
