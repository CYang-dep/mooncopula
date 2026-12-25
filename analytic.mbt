///|
fn log_add(a : Double, b : Double) -> Double {
  let m = a.max(b)
  m + @math.ln(@math.exp(a - m) + @math.exp(b - m))
}

///|
/// log(C(u,v)/u). Factoring out u avoids lost small mixed probabilities.
fn clayton_log_ratio(
  t : Double,
  u : Double,
  v : Double,
  cu~ : Double = 1.0 - u,
  cv~ : Double = 1.0 - v,
  lu~ : Double = @math.ln(u),
  lv~ : Double = @math.ln(v),
) -> Double {
  if t.abs() < 1.0e-12 {
    return lv + t * lu * lv
  }
  let z = if t > 0.0 {
    let b = -t * lv
    let log_b = if b > 40.0 {
      b + @math.ln_1p(-@math.exp(-b))
    } else {
      @math.ln(@math.expm1(b))
    }
    let w = t * lu + log_b
    if w > 40.0 {
      w + @math.ln_1p(@math.exp(-w))
    } else {
      @math.ln_1p(@math.exp(w))
    }
  } else {
    let q = @math.expm1(-t * lv) / @math.exp(-t * lu)
    // Near the support boundary q may already have rounded to -1.
    if q < -0.5 {
      clayton_sum(t, u, v, lu, lv, cu, cv) + t * lu
    } else {
      @math.ln_1p(q)
    }
  }
  -z / t
}

///|
/// Logarithm of the positive part; -infinity denotes zero support.
fn clayton_sum(
  t : Double,
  u : Double,
  v : Double,
  lu : Double,
  lv : Double,
  cu : Double,
  cv : Double,
) -> Double {
  if t < -0.5 {
    // Use the caller's original distances, not 1-(1-x), even when
    // the reflected coordinate did not round all the way to one.
    let epsilon = 1.0 + t
    let support = (if u < v { u - cv } else { v - cu }) +
      u * @math.expm1(-epsilon * lu) +
      v * @math.expm1(-epsilon * lv)
    return if support <= 0.0 { -1.0 / 0.0 } else { @math.ln(support) }
  }
  let a = @math.expm1(-t * lu)
  let b = @math.expm1(-t * lv)
  if a + b < -0.5 {
    // Subtract 1 from the larger power, not from the small positive term.
    let support = if lu < lv {
      @math.exp(-t * lu) + b
    } else {
      @math.exp(-t * lv) + a
    }
    return if support <= 0.0 { -1.0 / 0.0 } else { @math.ln(support) }
  }
  if a.is_inf() || b.is_inf() {
    let x = -t * lu
    let y = -t * lv
    let m = x.max(y)
    return m + @math.ln(@math.exp(x - m) + @math.exp(y - m) - @math.exp(-m))
  }
  @math.ln_1p(a + b)
}

///|
fn gumbel_sum(t : Double, lu : Double, lv : Double) -> Double {
  log_add(t * @math.ln(-lu), t * @math.ln(-lv))
}

///|
/// Stable Frank denominator; avoids subtracting nearly equal unit values.
fn frank_den(t : Double, u : Double, v : Double) -> Double {
  // Two same-sign terms: exp(-t*u)*(exp(-t*v)-1) + exp(-t)-exp(-t*v).
  // This factorization also avoids products of numbers close to one for t>>0.
  @math.exp(-t * u) * @math.expm1(-t * v) +
  @math.exp(-t * v) * @math.expm1(-t * (1.0 - v))
}

///|
fn base_cdf(
  c : Copula,
  u : Double,
  v : Double,
  cu~ : Double = 1.0 - u,
  cv~ : Double = 1.0 - v,
) -> Double {
  if u == 0.0 || v == 0.0 {
    return 0.0
  }
  if cu == 0.0 {
    return v
  }
  if cv == 0.0 {
    return u
  }
  let lu = if u > 0.5 { @math.ln_1p(-cu) } else { @math.ln(u) }
  let lv = if v > 0.5 { @math.ln_1p(-cv) } else { @math.ln(v) }
  let t = c.theta
  match c.family {
    Independence => u * v
    Clayton => {
      if t == -1.0 {
        return (if u < v { u - cv } else { v - cu }).max(0.0)
      }
      if t < -0.5 {
        return @math.exp(-clayton_sum(t, u, v, lu, lv, cu, cv) / t)
      }
      let a = u.min(v)
      let la = lu.min(lv)
      @math.exp(
        la +
        clayton_log_ratio(
          t,
          a,
          u.max(v),
          cu=cu.max(cv),
          cv=cu.min(cv),
          lu=la,
          lv=lu.max(lv),
        ),
      )
    }
    Gumbel =>
      @math.exp(-@math.exp(log_add(t * @math.ln(-lu), t * @math.ln(-lv)) / t))
    Frank => {
      if t.abs() < 1.0e-8 {
        return u * v * (1.0 + 0.5 * t * cu * cv)
      }
      let q = @math.expm1(-t * u) * @math.expm1(-t * v) / @math.expm1(-t)
      if q > -0.5 {
        -@math.ln_1p(q) / t
      } else {
        -@math.ln(frank_den(t, u, v) / @math.expm1(-t)) / t
      }
    }
  }
}

///|
/// P(X<=u,Y>v) without subtracting two nearly equal marginal CDFs.
fn base_mixed(
  c : Copula,
  u : Double,
  v : Double,
  cu~ : Double = 1.0 - u,
  cv~ : Double = 1.0 - v,
) -> Double {
  if u == 0.0 || cv == 0.0 {
    return 0.0
  }
  if v == 0.0 {
    return u
  }
  if cu == 0.0 {
    return cv
  }
  let lu = if u > 0.5 { @math.ln_1p(-cu) } else { @math.ln(u) }
  let lv = if v > 0.5 { @math.ln_1p(-cv) } else { @math.ln(v) }
  match c.family {
    Independence => u * cv
    Clayton => {
      if c.theta == -1.0 {
        return u.min(cv)
      }
      u * -@math.expm1(clayton_log_ratio(c.theta, u, v, cu~, cv~, lu~, lv~))
    }
    Gumbel => {
      let x = -lu
      let y = -lv
      let w = c.theta * (@math.ln(y) - @math.ln(x))
      let l = if w > 40.0 {
        w + @math.ln_1p(@math.exp(-w))
      } else {
        @math.ln_1p(@math.exp(w))
      }
      u * -@math.expm1(-x * @math.expm1(l / c.theta))
    }
    Frank =>
      base_cdf({ family: Frank, theta: -c.theta, rotation: R0, }, u, 1.0 - v)
  }
}

///|
/// Four-point Gauss integration on a smooth upper corner. Only used for
/// negative Clayton near (1,1), avoiding subtraction of opposing O(ab) terms.
fn clayton_upper_corner(
  c : Copula,
  u : Double,
  v : Double,
  a : Double,
  b : Double,
) -> Double {
  let nodes = [
    0.06943184420297371, 0.33000947820757187, 0.6699905217924281, 0.9305681557970262,
  ]
  let weights = [
    0.17392742256872693, 0.32607257743127307, 0.32607257743127307, 0.17392742256872693,
  ]
  let mut sum = 0.0
  for i in 0..<4 {
    for j in 0..<4 {
      sum = sum +
        weights[i] *
        weights[j] *
        @math.exp(base_log_density(c, u + a * nodes[i], v + b * nodes[j]))
    }
  }
  a * b * sum
}

///|
fn base_upper(
  c : Copula,
  u : Double,
  v : Double,
  cu~ : Double = 1.0 - u,
  cv~ : Double = 1.0 - v,
) -> Double raise CopulaError {
  let a = cu
  let b = cv
  if a == 0.0 || b == 0.0 {
    return 0.0
  }
  if u == 0.0 {
    return b
  }
  if v == 0.0 {
    return a
  }
  let lu = if u > 0.5 { @math.ln_1p(-a) } else { @math.ln(u) }
  let lv = if v > 0.5 { @math.ln_1p(-b) } else { @math.ln(v) }
  match c.family {
    Independence => a * b
    Frank => base_cdf(c, a, b) // Frank is radially symmetric, including theta<0.
    Clayton => {
      let t = c.theta
      if t == 0.0 {
        return a * b
      }
      if t == -1.0 {
        return (if a < b { a - v } else { b - u }).max(0.0)
      }
      if t < 0.0 && a + b < 0.01 {
        return clayton_upper_corner(c, u, v, a, b)
      }
      if t < -0.9 {
        let gap = a.min(b)
        let other = if a < b { v } else { u }
        if gap >= other {
          return gap - other + base_cdf(c, u, v, cu=a, cv=b)
        }
        // p=-theta, eps=1-p, z=other, w=1-gap, D=(1-w^p)/z^p.
        // Upper = gap-z*D + z*(1-D)*expm1(eps/p*log(1-D)).
        // Expand the first difference as well: all terms now vanish with eps.
        let epsilon = 1.0 + t
        let lw = if a < b { lu } else { lv }
        let lz = if a < b { lv } else { lu }
        let w = if a < b { u } else { v }
        let d = -@math.expm1(-t * lw) / @math.exp(-t * lz)
        let lead = -gap * @math.expm1(epsilon * lz) +
          @math.exp(epsilon * lz) * w * @math.expm1(-epsilon * lw)
        let log_rest = if d < 0.5 {
          @math.ln_1p(-d)
        } else {
          clayton_sum(t, u, v, lu, lv, a, b) + t * lz
        }
        return lead +
          other * @math.exp(log_rest) * @math.expm1(-epsilon / t * log_rest)
      }
      let cdf = base_cdf(c, u, v, cu=a, cv=b)
      if cdf == 0.0 {
        return (if a < b { a - v } else { b - u }).max(0.0)
      }
      let product = @math.expm1(t * lu) * @math.expm1(t * lv)
      if t > 0.0 && product > 0.5 {
        return a * b + cdf - u * v
      }
      let delta = -@math.ln_1p(-product) / t
      if t > 0.0 {
        a * b + cdf * -@math.expm1(-delta)
      } else {
        let result = a * b + u * v * @math.expm1(delta)
        if result <= 1.0e-6 * a * b {
          return integrate_cell(
            { family: Clayton, theta: t, rotation: R0, },
            u,
            1.0,
            v,
            1.0,
            0,
            [20000],
          )
        }
        result
      }
    }
    Gumbel => {
      if c.theta == 1.0 {
        return a * b
      }
      let x = -lu
      let y = -lv
      let r = x.min(y) / x.max(y)
      // Factor out (1+r) before taking logs. Near independence the
      // two norm logs agree to many digits, but their difference matters.
      let eps = c.theta - 1.0
      let change = r * @math.expm1(eps * @math.ln(r)) / (1.0 + r)
      let d = (@math.ln_1p(change) - eps * @math.ln_1p(r)) / c.theta
      let delta = (x + y) * -@math.expm1(d)
      a * b + base_cdf(c, u, v, cu=a, cv=b) * -@math.expm1(-delta)
    }
  }
}

///|
/// Closed-square CDF with exact margins and explicit finite validation.
pub fn Copula::cdf(
  self : Copula,
  u : Double,
  v : Double,
) -> Double raise CopulaError {
  probability(u, "u")
  probability(v, "v")
  if u == 0.0 || v == 0.0 {
    return 0.0
  }
  if u == 1.0 {
    return v
  }
  if v == 1.0 {
    return u
  }
  if self.family is Independence {
    return u * v
  }
  if self.family is Frank {
    let t = match self.rotation {
      R90 | R270 => -self.theta
      _ => self.theta
    }
    return checked_probability(
      base_cdf({ family: Frank, theta: t, rotation: R0, }, u, v),
    )
  }
  let value = match self.rotation {
    R0 => base_cdf(self, u, v)
    R90 => base_mixed(self, v, 1.0 - u, cu=1.0 - v, cv=u)
    R180 => base_upper(self, 1.0 - u, 1.0 - v, cu=u, cv=v)
    R270 => base_mixed(self, u, 1.0 - v, cu=1.0 - u, cv=v)
  }
  checked_probability(value)
}

///|
fn base_log_density(
  c : Copula,
  u : Double,
  v : Double,
  cu~ : Double = 1.0 - u,
  cv~ : Double = 1.0 - v,
  lu~ : Double = @math.ln(u),
  lv~ : Double = @math.ln(v),
) -> Double {
  let t = c.theta
  if (c.family is Clayton || c.family is Frank) && t == 0.0 {
    return 0.0
  }
  if c.family is Gumbel && t == 1.0 {
    return 0.0
  }
  if c.family is Clayton && t.abs() < 1.0e-12 {
    return t * (1.0 + lu) * (1.0 + lv)
  }
  if c.family is Frank && t.abs() < 1.0e-8 {
    return 0.5 * t * (1.0 - 2.0 * u) * (1.0 - 2.0 * v)
  }
  match c.family {
    Independence => 0.0
    Clayton => {
      let ls = clayton_sum(t, u, v, lu, lv, cu, cv)
      if ls.is_inf() {
        return -1.0 / 0.0
      }
      @math.ln_1p(t) - (1.0 + t) * (lu + lv) - (2.0 + 1.0 / t) * ls
    }
    Gumbel => {
      let ls = gumbel_sum(t, lu, lv)
      let z = @math.exp(ls / t)
      -z -
      lu -
      lv +
      (t - 1.0) * (@math.ln(-lu) + @math.ln(-lv)) +
      (2.0 / t - 2.0) * ls +
      @math.ln_1p((t - 1.0) / z)
    }
    Frank =>
      @math.ln((-t * @math.expm1(-t)).abs()) -
      t * (u + v) -
      2.0 * @math.ln(frank_den(t, u, v).abs())
  }
}

///|
/// Log density is preferred for fitting, including near singular boundaries.
pub fn Copula::log_density(
  self : Copula,
  u : Double,
  v : Double,
) -> Double raise CopulaError {
  interior(u, "u")
  interior(v, "v")
  let (a, b) = match self.rotation {
    R0 => (u, v)
    R90 => (1.0 - u, v)
    R180 => (1.0 - u, 1.0 - v)
    R270 => (u, 1.0 - v)
  }
  if self.family is Clayton && self.theta == -1.0 {
    raise InvalidInput("countermonotonic Clayton has no ordinary density")
  }
  // A reflected interior coordinate may round to 1. Keep its log separately.
  let lu = match self.rotation {
    R90 | R180 => @math.ln_1p(-u)
    _ => @math.ln(u)
  }
  let lv = match self.rotation {
    R180 | R270 => @math.ln_1p(-v)
    _ => @math.ln(v)
  }
  let cu = if self.rotation is R90 || self.rotation is R180 {
    u
  } else {
    1.0 - u
  }
  let cv = if self.rotation is R180 || self.rotation is R270 {
    v
  } else {
    1.0 - v
  }
  let result = base_log_density(self, a, b, cu~, cv~, lu~, lv~)
  if result.is_nan() || result == 1.0 / 0.0 {
    raise NumericalFailure("non-finite log density")
  }
  result
}

///|
/// Density on the open square; boundary singularities are rejected.
pub fn Copula::density(
  self : Copula,
  u : Double,
  v : Double,
) -> Double raise CopulaError {
  let value = @math.exp(self.log_density(u, v))
  if value.is_inf() || value.is_nan() {
    raise NumericalFailure("density overflow; use log_density")
  }
  value
}

///|
/// Conditional mass location for countermonotonic Clayton after rotation.
fn clayton_atom(rotation : Rotation, u : Double) -> Double {
  match rotation {
    R0 | R180 => 1.0 - u
    R90 | R270 => u
  }
}

///|
/// Conditional CDF, including the right-continuous step at a singular atom.
pub fn Copula::conditional(
  self : Copula,
  u : Double,
  v : Double,
) -> Double raise CopulaError {
  interior(u, "conditioning u")
  probability(v, "v")
  let t = self.theta
  if v == 0.0 || v == 1.0 || t == 0.0 || (self.family is Gumbel && t == 1.0) {
    return v
  }
  if self.family is Clayton && t == -1.0 {
    // Reflecting 1-H at a jump would drop the mass at equality.
    let atom = clayton_atom(self.rotation, u)
    return if v < atom { 0.0 } else { 1.0 }
  }
  if self.family is Frank {
    // Reflection in one coordinate is the same family with opposite sign.
    let k = match self.rotation {
      R90 | R270 => -t
      _ => t
    }
    return checked_probability(
      if k.abs() < 1.0e-8 {
        v + 0.5 * k * v * (1.0 - v) * (1.0 - 2.0 * u)
      } else {
        @math.exp(-k * u) * @math.expm1(-k * v) / frank_den(k, u, v)
      },
    )
  }
  let (a, lu) = match self.rotation {
    R90 | R180 => (1.0 - u, @math.ln_1p(-u))
    _ => (u, @math.ln(u))
  }
  let reflected = self.rotation is R180 || self.rotation is R270
  let b = if reflected { 1.0 - v } else { v }
  let lv = if reflected { @math.ln_1p(-v) } else { @math.ln(v) }
  let cu = if self.rotation is R90 || self.rotation is R180 {
    u
  } else {
    1.0 - u
  }
  let cv = if reflected { v } else { 1.0 - v }
  let log_h = match self.family {
    // H=(C/u)^(theta+1). Evaluate the ratio before taking its complement.
    Clayton => (t + 1.0) * clayton_log_ratio(t, a, b, cu~, cv~, lu~, lv~)
    Gumbel => {
      let x = -lu
      let y = -lv
      let w = t * (@math.ln(y) - @math.ln(x))
      let l = if w > 40.0 {
        w + @math.ln_1p(@math.exp(-w))
      } else {
        @math.ln_1p(@math.exp(w))
      }
      let increment = if l > t {
        @math.exp(gumbel_sum(t, lu, lv) / t) - x
      } else {
        x * @math.expm1(l / t)
      }
      -increment - (t - 1.0) * l / t
    }
    _ => lv
  }
  checked_probability(
    if reflected {
      -@math.expm1(log_h)
    } else {
      @math.exp(log_h)
    },
  )
}
