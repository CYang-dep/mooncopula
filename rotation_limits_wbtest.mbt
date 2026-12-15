///|
test "singular Clayton conditional includes the atom after every rotation" {
  for rotation in [R0, R90, R180, R270] {
    let model = Copula::new(Clayton, -1.0, rotation~)
    let atom = match rotation {
      R0 | R180 => 0.75
      R90 | R270 => 0.25
    }
    assert_eq(model.conditional(0.25, atom - 1.0e-8), 0.0)
    assert_eq(model.conditional(0.25, atom), 1.0)
    assert_eq(model.conditional(0.25, atom + 1.0e-8), 1.0)
  }
}

///|
test "rotated independent conditional retains representable probabilities" {
  for
    (family, theta) in [
      (Independence, 0.0),
      (Frank, 0.0),
      (Clayton, 0.0),
      (Gumbel, 1.0),
    ] {
    for rotation in [R0, R90, R180, R270] {
      let model = Copula::new(family, theta, rotation~)
      assert_eq(model.conditional(0.3, 1.0e-40), 1.0e-40)
      assert_eq(model.density(1.0e-40, 0.5), 1.0)
    }
  }
}

///|
test "reflected conditional lower tail follows the Clayton boundary density" {
  // dH/dv at v=1 is (1+t)*u^t in the base model.
  let c = Copula::new(Clayton, 2.0, rotation=R270)
  close(c.conditional(0.5, 1.0e-40) / 1.0e-40, 0.75, 1.0e-12)
}

///|
test "reflected Frank conditional agrees with the opposite sign family" {
  let c = Copula::new(Frank, 2.0, rotation=R270)
  let slope = 2.0 * @math.exp(1.0) / @math.expm1(2.0)
  close(c.conditional(0.5, 1.0e-40) / 1.0e-40, slope, 1.0e-12)
}

///|
test "reflected Gumbel lower tail preserves the quadratic leading term" {
  // At x=-log(u)=1, t=2, 1-H(1-v|u) ~ v^2.
  let c = Copula::new(Gumbel, 2.0, rotation=R270)
  close(c.conditional(@math.exp(-1.0), 1.0e-40) / 1.0e-80, 1.0, 1.0e-12)
}

///|
test "reflected Gumbel log density keeps the original open coordinate" {
  let c = Copula::new(Gumbel, 2.0, rotation=R90)
  close(c.density(1.0e-40, @math.exp(-1.0)) / 1.0e-40, 2.0, 1.0e-12)
}

///|
test "negative Clayton supports a reflected interior point near a corner" {
  // t=-1/2: S=sqrt(1-u)+sqrt(v)-1, H=S/sqrt(1-u), c=1/(2 sqrt((1-u)v)).
  let c = Copula::new(Clayton, -0.5, rotation=R90)
  close(c.conditional(1.0e-40, 1.0e-40) / 1.0e-20, 1.0, 1.0e-12)
  close(c.density(1.0e-40, 1.0e-40) / 5.0e19, 1.0, 1.0e-12)
  assert_eq(c.density(1.0e-18, 1.0e-40), 0.0)
}
