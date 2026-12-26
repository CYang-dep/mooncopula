///|
/// Exact numerator and denominator of a positive binary64 up to 30. Even subnormal
/// values need at most 1074 fractional bits.
fn step_fraction(x : Double) -> (@bigint.BigInt, @bigint.BigInt) {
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
/// Undo both reflections before any rounding. j/n is an exact empirical
/// grid point, not the binary64 approximation used by conditional().
priv struct StepPoint {
  x : @bigint.BigInt
  dx : @bigint.BigInt
  q : @bigint.BigInt
  dq : @bigint.BigInt
  j : Int32
  n : Int32
}

///|
fn step_int(i : Int32) -> @bigint.BigInt {
  @bigint.BigInt::from_int(i)
}

///|
/// Return an exact b-th root (b a power of two), or decline this fast path.
fn step_root(z : @bigint.BigInt, b : Int32) -> @bigint.BigInt? {
  let mut a = z
  let mut m = b
  while m > 1 {
    let mut r = step_int(1) << ((a.bit_length() + 1) / 2)
    while true {
      let next = (r + a / r) >> 1
      if next >= r {
        break
      }
      r = next
    }
    if r * r != a {
      return None
    }
    a = r
    m = m / 2
  }
  Some(a)
}

///|
/// Compare H with q by integer cross multiplication whenever the roots of
/// the two rational coordinates are rational. For |theta|=a/b and X=x^|t|,
/// V=v^|t|, H^a is (V/(V+X*(1-V)))^(a+b) for positive Clayton, and
/// (max(0,X+V-1)/X)^(b-a) for negative Clayton. No rounding at equality.
fn StepPoint::algebraic(self : StepPoint, t : Double) -> Int32? {
  let mut b = 1
  let mut order = t.abs()
  while order != order.floor() {
    // A reduced nontrivial grid fraction with n <= 4096 cannot have a
    // rational 16th root. Higher orders use the precision fallback.
    if b == 8 {
      return None
    }
    b *= 2
    order *= 2.0
  }
  let a = order.to_int()
  let shift = self.x.ctz()
  let power = if t > 0.0 { b + a } else { b - a }
  // Bound intermediate integers for large orders and subnormal inputs.
  if (self.dx.bit_length() - shift + 13) * a * power + self.dq.bit_length() * a >
    16384 {
    return None
  }
  let mut g = self.n
  let mut rem = self.j
  while rem != 0 {
    let tmp = g % rem
    g = rem
    rem = tmp
  }
  guard step_root(step_int(self.j / g), b) is Some(v) else { return None }
  guard step_root(step_int(self.n / g), b) is Some(dv) else { return None }
  guard step_root(self.x >> shift, b) is Some(x) else { return None }
  guard step_root(self.dx >> shift, b) is Some(dx) else { return None }
  let exponent = step_int(a)
  let xp = x.pow(exponent)
  let dxp = dx.pow(exponent)
  let vp = v.pow(exponent)
  let dvp = dv.pow(exponent)
  let (num, den) = if t > 0.0 {
    let base = vp * dxp
    (base, base + xp * (dvp - vp))
  } else {
    let base = xp * dvp
    let gap = dxp * (dvp - vp)
    if base <= gap {
      return Some(-1)
    }
    (base - gap, base)
  }
  let m = step_int(power)
  Some(
    (num.pow(m) * self.dq.pow(exponent)).compare(
      den.pow(m) * self.q.pow(exponent),
    ),
  )
}

///|
/// The slow path is only for uncertain comparisons. All numbers have a
/// common fixed-point scale 2^bits. Log range reduction puts z=(a-b)/(a+b)
/// in [0,1/3], so successive powers in 2*atanh(z) shrink by at least 9x.
fn step_log_unit(
  a : @bigint.BigInt,
  b : @bigint.BigInt,
  bits : Int32,
) -> @bigint.BigInt {
  let z = ((a - b) << bits) / (a + b)
  let square = (z * z) >> bits
  let mut term = z
  let mut sum = z
  let mut i = 3
  while !term.is_zero() {
    term = (term * square) >> bits
    sum = sum + term / step_int(i)
    i += 2
  }
  sum << 1
}

///|
priv struct StepPrecision {
  bits : Int32
  one : @bigint.BigInt
  ln2 : @bigint.BigInt
}

///|
/// Natural log of a/b, without converting either integer to binary64.
fn StepPrecision::log(
  self : StepPrecision,
  a : @bigint.BigInt,
  b : @bigint.BigInt,
) -> @bigint.BigInt {
  if a < b {
    return -self.log(b, a)
  }
  let k = a.bit_length() - b.bit_length()
  let power = if a < b << k { k - 1 } else { k }
  step_int(power) * self.ln2 + step_log_unit(a, b << power, self.bits)
}

///|
/// exp(-z), z >= 0. The alternating series is evaluated only on [0,1/16].
/// The early zero is smaller than a single fixed-point unit, even for
/// negative Clayton very close to -1 (where z itself can be enormous).
fn StepPrecision::decay(
  self : StepPrecision,
  z : @bigint.BigInt,
) -> @bigint.BigInt {
  if z >= self.one * step_int(self.bits) {
    return step_int(0)
  }
  let halves = (z.bit_length() - self.bits + 4).max(0)
  let r = z >> halves
  let mut sum = self.one
  let mut term = self.one
  let mut i = 1
  while !term.is_zero() {
    term = ((term * r) >> self.bits) / step_int(i)
    sum = if i % 2 == 1 { sum - term } else { sum + term }
    i += 1
  }
  for _ in 0..<halves {
    sum = (sum * sum) >> self.bits
  }
  sum
}

///|
/// Return a signed quantity with the sign of H(j/n | x)-q. Factor the
/// inequalities so no enormous positive exponential or rounded 1-q is used.
fn StepPoint::residual(
  self : StepPoint,
  c : Copula,
  bits : Int32,
) -> @bigint.BigInt {
  let one = step_int(1) << bits
  let f : StepPrecision = {
    bits,
    one,
    ln2: step_log_unit(step_int(2), step_int(1), bits),
  }
  let (num, den) = step_fraction(c.theta.abs())
  let t = (num << bits) / den
  let j = step_int(self.j)
  let n = step_int(self.n)
  let q = (self.q << bits) / self.dq
  if c.family is Frank {
    // Frank(-t) reflects x. Compare the conditional odds with q/(1-q).
    let x = if c.theta < 0.0 { self.dx - self.x } else { self.x }
    let u = f.decay(t * x / self.dx)
    let v = f.decay(t * j / n)
    let gap = f.decay(t * (n - j) / n)
    return ((((u * (one - v)) >> bits) * (one - q)) >> bits) -
      ((((v * (one - gap)) >> bits) * q) >> bits)
  }
  let a = f.log(self.dx, self.x)
  let b = f.log(n, j)
  let y = f.log(self.dq, self.q)
  if c.family is Clayton {
    let u = f.decay((t * a) >> bits)
    let v = f.decay((t * b) >> bits)
    if c.theta > 0.0 {
      let w = f.decay(t * y / (one + t))
      return ((v * (one - w)) >> bits) -
        ((((u * (one - v)) >> bits) * w) >> bits)
    }
    let w = f.decay(t * y / (one - t))
    return ((u * (one - w)) >> bits) - (one - v)
  }
  // Gumbel: l=log(1+(b/a)^t)/t; H=exp(-a*expm1(l)-(t-1)*l).
  let delta = f.log(b, a)
  let d = (t * delta.abs()) >> bits
  let pos = if delta > step_int(0) { d } else { step_int(0) }
  let l = ((pos + f.log(one + f.decay(d), one)) << bits) / t
  let w = f.decay(l)
  ((y * w) >> bits) -
  ((a * (one - w)) >> bits) -
  (((((t - one) * l) >> bits) * w) >> bits)
}

///|
/// At theta=2, commensurate log coordinates can form a right triangle.
/// Reduce the dyadic denominators to 2^a and 2^b. If x^b=v^a and
/// c^2=a^2+b^2 then H^a=x^(c-a)*(a/c)^a. This certifies true equalities
/// rather than treating a small transcendental residual as zero.
fn StepPoint::gumbel_triangle(self : StepPoint) -> Int32? {
  let mut j = self.j
  let mut n = self.n
  let mut b = 0
  while n % 2 == 0 {
    n = n / 2
    b += 1
  }
  if j % n != 0 {
    return None
  }
  j = j / n
  while j % 2 == 0 {
    j = j / 2
    b -= 1
  }
  let shift = self.x.ctz()
  let x = self.x >> shift
  let dx = self.dx >> shift
  let a = dx.bit_length() - 1
  let square = a * a + b * b
  let c = square.to_double().sqrt().to_int()
  // b <= 12; an integral hypotenuse implies 2*a+1 <= b^2.
  if c * c != square || x.pow(step_int(b)) != step_int(j).pow(step_int(a)) {
    return None
  }
  let d = step_int(c - a)
  let left = x.pow(d) * (step_int(a) * self.dq).pow(step_int(a))
  let right = dx.pow(d) * (step_int(c) * self.q).pow(step_int(a))
  Some(left.compare(right))
}

///|
fn StepPoint::compare_probability(
  self : StepPoint,
  c : Copula,
) -> Int32 raise CopulaError {
  if c.family is Clayton {
    if self.algebraic(c.theta) is Some(sign) {
      return sign
    }
  } else if c.family is Gumbel && c.theta == 2.0 {
    if self.gumbel_triangle() is Some(sign) {
      return sign
    }
  } else if c.family is Frank &&
    self.j * 2 == self.n &&
    self.x * step_int(2) == self.dx &&
    self.q * step_int(2) == self.dq {
    return 0
  }
  // Retain small inputs and extra bits for cancellation at independence.
  // With binary64 inputs, even the second pass has a finite bit budget.
  let (_, dt) = step_fraction(c.theta.abs())
  let extra = (dt.bit_length() - 54).max(0)
  let size = self.dx.bit_length().max(self.dq.bit_length())
  let bits = 160 + size + 3 * extra
  for precision in [bits, bits + 640] {
    let r = self.residual(c, precision)
    // Reserve guard bits for series truncation, range reduction, and the
    // 1/(1+t) factor (at most 2^53). Never interpret uncertainty as a tie.
    if r.abs().bit_length() > 96 {
      return r.compare_int(0)
    }
  }
  raise NumericalFailure("unable to resolve the conditional empirical step")
}

///|
fn scenario_below(
  c : Copula,
  p : Pair,
  k : Int32,
  n : Int32,
  h : Double,
) -> Bool raise CopulaError {
  // For a decreasing singular law the atom 1-u can round onto a grid
  // point from above. Compare n*(1-u) with k before rounding either one.
  // For the increasing law the original u is already representable;
  // keep the same quantile convention on both identical margins.
  if c.family is Clayton && c.theta == -1.0 {
    if c.rotation is R0 || c.rotation is R180 {
      let (u, du) = step_fraction(p.x)
      return step_int(n) * (du - u) > step_int(k) * du
    }
    return h < p.y
  }
  if c.is_product() {
    return h < p.y
  }
  let flip_x = c.rotation is R90 || c.rotation is R180
  let flip_y = c.rotation is R180 || c.rotation is R270
  let j = if flip_y { n - k } else { k }
  // The filter only selects the comparison algorithm. A negative Clayton
  // support edge can amplify grid rounding even if H is far from q.
  if (h - p.y).abs() > 1.0e-9 {
    if !(c.family is Clayton && c.theta <= -0.5) {
      return h < p.y
    }
    let x = if flip_x { 1.0 - p.x } else { p.x }
    let v = j.to_double() / n.to_double()
    if (@math.pow(x, -c.theta) + @math.pow(v, -c.theta) - 1.0).abs() > 1.0e-9 {
      return h < p.y
    }
  }
  let (u, du) = step_fraction(p.x)
  let (q, dq) = step_fraction(p.y)
  let point : StepPoint = {
    x: if flip_x {
      du - u
    } else {
      u
    },
    dx: du,
    q: if flip_y {
      dq - q
    } else {
      q
    },
    dq,
    j,
    n,
  }
  let sign = point.compare_probability(c)
  if flip_y {
    sign > 0
  } else {
    sign < 0
  }
}
