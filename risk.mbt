///|
/// Joint event decomposition for uniform thresholds, evaluated in one model.
#derive(Debug)
pub struct JointRisk {
  lower_both : Double
  upper_both : Double
  upper_either : Double
  x_above_y_below : Double
  x_below_y_above : Double
}

///|
pub extend JointRisk with @debug.Debug::{to_repr}

///|
pub fn Copula::risk(
  self : Copula,
  u : Double,
  v : Double,
) -> JointRisk raise CopulaError {
  probability(u, "u")
  probability(v, "v")
  if self.is_product() {
    let a = 1.0 - u
    let b = 1.0 - v
    return {
      lower_both: u * v,
      upper_both: a * b,
      upper_either: a + u * b,
      x_above_y_below: a * v,
      x_below_y_above: u * b,
    }
  }
  if self.family is Frank {
    let t = match self.rotation {
      R90 | R270 => -self.theta
      _ => self.theta
    }
    let c = { family: self.family, theta: t, rotation: R0, }
    let lower = base_cdf(c, u, v)
    let upper = base_upper(c, u, v)
    let m = base_mixed(c, v, u)
    let n = base_mixed(c, u, v)
    return {
      lower_both: checked_probability(lower),
      upper_both: checked_probability(upper),
      upper_either: checked_probability(upper + m + n),
      x_above_y_below: checked_probability(m),
      x_below_y_above: checked_probability(n),
    }
  }
  let (a, b) = match self.rotation {
    R0 => (u, v)
    R90 => (1.0 - u, v)
    R180 => (1.0 - u, 1.0 - v)
    R270 => (u, 1.0 - v)
  }
  let ca = match self.rotation {
    R90 | R180 => u
    _ => 1.0 - u
  }
  let cb = match self.rotation {
    R180 | R270 => v
    _ => 1.0 - v
  }
  let l = base_cdf(self, a, b, cu=ca, cv=cb)
  let h = base_upper(self, a, b, cu=ca, cv=cb)
  let m = base_mixed(self, b, a, cu=cb, cv=ca)
  let n = base_mixed(self, a, b, cu=ca, cv=cb)
  let (lower, upper, x_above, x_below) = match self.rotation {
    R0 => (l, h, m, n)
    R90 => (m, n, l, h)
    R180 => (h, l, n, m)
    R270 => (n, m, h, l)
  }
  {
    lower_both: checked_probability(lower),
    upper_both: checked_probability(upper),
    upper_either: checked_probability(upper + x_above + x_below),
    x_above_y_below: checked_probability(x_above),
    x_below_y_above: checked_probability(x_below),
  }
}

///|
/// Continuous rectangle mass using inclusion-exclusion, with explicit order.
pub fn Copula::rectangle(
  self : Copula,
  lo_u : Double,
  hi_u : Double,
  lo_v : Double,
  hi_v : Double,
) -> Double raise CopulaError {
  probability(lo_u, "lo_u")
  probability(hi_u, "hi_u")
  probability(lo_v, "lo_v")
  probability(hi_v, "hi_v")
  if lo_u > hi_u || lo_v > hi_v {
    raise InvalidInput("reversed rectangle")
  }
  if lo_u == hi_u || lo_v == hi_v {
    return 0.0
  }
  // Uniform margins determine full strips exactly, even for singular laws.
  if lo_v == 0.0 && hi_v == 1.0 {
    return hi_u - lo_u
  }
  if lo_u == 0.0 && hi_u == 1.0 {
    return hi_v - lo_v
  }
  if self.is_product() {
    return (hi_u - lo_u) * (hi_v - lo_v)
  }
  if self.family is Clayton && self.theta == -1.0 {
    return match self.rotation {
      R90 | R270 => (hi_u.min(hi_v) - lo_u.max(lo_v)).max(0.0)
      _ => {
        // Intersect [lo_u,hi_u] with [1-hi_v,1-lo_v] without
        // rounding a narrow interval away when subtracting it from one.
        let overlap_low = if lo_u < lo_v {
          1.0 - lo_v - lo_u
        } else {
          1.0 - lo_u - lo_v
        }
        let overlap_high = if hi_u < hi_v {
          hi_u - (1.0 - hi_v)
        } else {
          hi_v - (1.0 - hi_u)
        }
        (hi_u - lo_u)
        .min(hi_v - lo_v)
        .min(overlap_low)
        .min(overlap_high)
        .max(0.0)
      }
    }
  }
  let cells = Array::makei(4, fn(i) raise CopulaError {
    self.risk(
      if i % 2 == 0 {
        lo_u
      } else {
        hi_u
      },
      if i < 2 {
        lo_v
      } else {
        hi_v
      },
    )
  })
  let mut mass = 0.0
  let mut scale = 1.0 / 0.0
  // Choose the quadrant with the smallest subtraction scale, not merely the
  // nearest geometric corner: strong dependence can make a mixed cell tiny.
  for direction in 0..<4 {
    let values = cells.map(fn(r) {
      match direction {
        0 => r.lower_both
        1 => r.upper_both
        2 => r.x_above_y_below
        _ => r.x_below_y_above
      }
    })
    let size = values.fold(init=0.0, fn(a, b) { a + b.abs() })
    if size < scale {
      scale = size
      mass = if direction < 2 {
        values[0] - values[1] - (values[2] - values[3])
      } else {
        values[1] - values[0] - (values[3] - values[2])
      }
    }
  }
  // In a thin Gumbel cell the corners involve powers of logarithms.
  // Relative errors there are larger than one rounding of a probability;
  // leave more headroom before dividing by the small corner difference.
  let cancellation = if self.family is Gumbel &&
    (hi_u - lo_u).max(hi_v - lo_v) <= 1.0e-4 {
    1.0e-5
  } else {
    1.0e-8
  }
  if mass > cancellation * scale {
    return checked_probability(mass)
  }
  // Resolve thin-cell cancellation using positive density, with explicit work
  // and convergence limits. Never turn an unresolved positive cell into zero.
  if self.family is Clayton && self.theta < 0.0 {
    let (a, b, ca, cb) = match self.rotation {
      R0 => (hi_u, hi_v, 1.0 - hi_u, 1.0 - hi_v)
      R90 => (1.0 - lo_u, hi_v, lo_u, 1.0 - hi_v)
      R180 => (1.0 - lo_u, 1.0 - lo_v, lo_u, lo_v)
      R270 => (hi_u, 1.0 - lo_v, 1.0 - hi_u, lo_v)
    }
    if base_cdf(self, a, b, cu=ca, cv=cb) == 0.0 {
      return 0.0
    }
  }
  checked_probability(integrate_cell(self, lo_u, hi_u, lo_v, hi_v, 0, [20000]))
}

///|
/// Preserve sub-cell offsets in the support sum near the countermonotonic
/// boundary. Rounding each quadrature coordinate first loses these offsets.
fn cell_density(
  c : Copula,
  a : Double,
  b : Double,
  dx : Double,
  dy : Double,
) -> Double raise CopulaError {
  let x = a + dx
  let y = b + dy
  if x == 0.0 || y == 0.0 || x == 1.0 || y == 1.0 {
    raise NumericalFailure("rectangle has no representable interior node")
  }
  if !(c.family is Clayton) || c.theta >= -0.5 {
    return c.density(x, y)
  }
  let (u, v, linear) = match c.rotation {
    R0 => (x, y, (if a < b { a - (1.0 - b) } else { b - (1.0 - a) }) + dx + dy)
    R90 => (1.0 - x, y, b - a - dx + dy)
    R180 =>
      (
        1.0 - x,
        1.0 - y,
        (if a < b { 1.0 - b - a } else { 1.0 - a - b }) - dx - dy,
      )
    R270 => (x, 1.0 - y, a - b + dx - dy)
  }
  let epsilon = 1.0 + c.theta
  let lu = if c.rotation is R90 || c.rotation is R180 {
    @math.ln_1p(-x)
  } else {
    @math.ln(u)
  }
  let lv = if c.rotation is R180 || c.rotation is R270 {
    @math.ln_1p(-y)
  } else {
    @math.ln(v)
  }
  let support = linear +
    u * @math.expm1(-epsilon * lu) +
    v * @math.expm1(-epsilon * lv)
  if support <= 0.0 {
    return 0.0
  }
  @math.exp(
    @math.ln(epsilon) -
    epsilon * (lu + lv) -
    (2.0 + 1.0 / c.theta) * @math.ln(support),
  )
}

///|
/// Adaptive positive quadrature is only a fallback for ill-conditioned cells.
fn integrate_cell(
  c : Copula,
  a : Double,
  b : Double,
  d : Double,
  e : Double,
  depth : Int32,
  budget : Array[Int32],
  tolerance~ : Double = 0.0,
) -> Double raise CopulaError {
  // Work in distances from the upper edge before placing quadrature
  // nodes. For endpoints >= 1/2 these subtractions are exact. Otherwise
  // both quadrature orders can round to the same two endpoints (or 1).
  if a >= 0.5 || d >= 0.5 {
    let flip_x = (c.rotation is R90 || c.rotation is R180) != (a >= 0.5)
    let flip_y = (c.rotation is R270 || c.rotation is R180) != (d >= 0.5)
    let rotation : Rotation = match (flip_x, flip_y) {
      (false, false) => R0
      (true, false) => R90
      (true, true) => R180
      (false, true) => R270
    }
    let (lo, hi) = if a >= 0.5 { (1.0 - b, 1.0 - a) } else { (a, b) }
    let (bottom, top) = if d >= 0.5 { (1.0 - e, 1.0 - d) } else { (d, e) }
    return integrate_cell(
      { ..c, rotation, },
      lo,
      hi,
      bottom,
      top,
      depth,
      budget,
      tolerance~,
    )
  }
  if budget[0] < 80 {
    raise NumericalFailure("rectangle quadrature budget exhausted")
  }
  budget[0] = budget[0] - 80
  let nodes = [
    0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970262,
  ]
  let weights = [
    0.17392742256872693, 0.32607257743127307, 0.32607257743127307, 0.17392742256872693,
  ]
  let mut high = 0.0
  for i in 0..<4 {
    for j in 0..<4 {
      high = high +
        weights[i] *
        weights[j] *
        cell_density(c, a, d, (b - a) * nodes[i], (e - d) * nodes[j])
    }
  }
  let low = high
  high = 0.0
  let nodes8 = [
    0.01985507175123188, 0.10166676129318664, 0.2372337950418355, 0.4082826787521751,
    0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681,
  ]
  let weights8 = [
    0.05061426814518813, 0.11119051722668724, 0.15685332293894365, 0.18134189168918099,
    0.18134189168918099, 0.15685332293894365, 0.11119051722668724, 0.05061426814518813,
  ]
  for i in 0..<8 {
    for j in 0..<8 {
      high = high +
        weights8[i] *
        weights8[j] *
        cell_density(c, a, d, (b - a) * nodes8[i], (e - d) * nodes8[j])
    }
  }

  // A high density can turn an unrepresentable area into a normal mass.
  // Apply the longer side first, also for the error estimate.
  let long_side = (b - a).max(e - d)
  let short_side = (b - a).min(e - d)
  let mass = high * long_side * short_side
  let allowed = tolerance.max(1.0e-8 * mass)
  if (high - low).abs() * long_side * short_side <= allowed &&
    (high > 0.0 || tolerance > 0.0) {
    if mass == 0.0 && tolerance == 0.0 {
      raise NumericalFailure("rectangle probability underflows binary64")
    }
    return mass
  }
  if depth >= 10 {
    raise NumericalFailure("rectangle quadrature did not converge")
  }
  let m = a + (b - a) / 2.0
  let n = d + (e - d) / 2.0
  if m == a || m == b || n == d || n == e {
    raise NumericalFailure("rectangle cannot be resolved in binary64")
  }
  integrate_cell(c, a, m, d, n, depth + 1, budget, tolerance=allowed / 4.0) +
  integrate_cell(c, m, b, d, n, depth + 1, budget, tolerance=allowed / 4.0) +
  integrate_cell(c, a, m, n, e, depth + 1, budget, tolerance=allowed / 4.0) +
  integrate_cell(c, m, b, n, e, depth + 1, budget, tolerance=allowed / 4.0)
}

///|
/// Expected waiting time under independent, identically distributed event periods.
/// Zero probability gives None, never an artificial finite return period.
pub fn return_period(
  event_probability : Double,
  period_length : Double,
) -> Double? raise CopulaError {
  probability(event_probability, "event probability")
  finite(period_length, "period length")
  if period_length <= 0.0 {
    raise InvalidInput("period length must be positive")
  }
  if event_probability == 0.0 {
    return None
  }
  let result = period_length / event_probability
  if result.is_inf() {
    raise NumericalFailure("return period overflow")
  }
  Some(result)
}

///|
/// P(V>v | U>u), a threshold event; differs from conditional(v|u) at a point.
pub fn Copula::conditional_exceedance(
  self : Copula,
  u : Double,
  v : Double,
) -> Double raise CopulaError {
  probability(u, "u")
  probability(v, "v")
  if u == 1.0 {
    raise InvalidInput("conditioning event has zero probability")
  }
  let joint = self.risk(u, v).upper_both
  let t = self.theta
  if joint < 1.0e-280 && v < 1.0 {
    // Division by the conditioning mass may recover a normal result
    // even if rounding the numerator alone loses every significant bit.
    if self.rotation is R180 && self.family is Clayton && t > -1.0 && t < 0.0 {
      let ratio = clayton_log_ratio(
        t,
        1.0 - u,
        1.0 - v,
        cu=u,
        cv=v,
        lu=@math.ln_1p(-u),
        lv=@math.ln_1p(-v),
      )
      return checked_probability(@math.exp(ratio))
    }
    if (self.rotation is R90 || self.rotation is R270) &&
      t > 0.0 &&
      (self.family is Clayton || self.family is Gumbel) {
      // Mixed mass = a*(1-exp(-increment)), a >= 2^-53. Here the
      // increment is below 1e-263; its leading term is sufficient.
      let (la, b) = if self.rotation is R90 {
        (@math.ln_1p(-u), v)
      } else {
        (@math.ln_1p(-v), u)
      }
      let y = -@math.ln(b)
      let log_increment = if self.family is Clayton {
        let z = t * y
        t * la +
        (if z > 40.0 { z } else { @math.ln(@math.expm1(z)) }) -
        @math.ln(t)
      } else {
        @math.ln(-la / t) + t * (@math.ln(y) - @math.ln(-la))
      }
      return checked_probability(
        @math.exp(log_increment + (la - @math.ln_1p(-u))),
      )
    }
  }
  checked_probability(joint / (1.0 - u))
}

///|
/// Theoretical asymptotic same-tail coefficients; no inference from data.
pub fn Copula::tail_coefficients(self : Copula) -> (Double, Double) {
  if self.family is Clayton && self.theta == -1.0 {
    return match self.rotation {
      R90 | R270 => (1.0, 1.0)
      _ => (0.0, 0.0)
    }
  }
  let (lower, upper) = match self.family {
    Independence => (0.0, 0.0)
    Clayton =>
      (
        if self.theta > 0.0 {
          @math.exp(-@math.ln(2.0) / self.theta)
        } else {
          0.0
        },
        0.0,
      )
    Gumbel =>
      (0.0, -2.0 * @math.expm1(@math.ln(2.0) * (1.0 - self.theta) / self.theta))
    Frank => (0.0, 0.0)
  }
  match self.rotation {
    R0 => (lower, upper)
    R180 => (upper, lower)
    R90 | R270 => (0.0, 0.0)
  }
}
