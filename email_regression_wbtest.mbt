///|
test "email reproduction negative Clayton fit" {
  let data = [{ x: 0.2, y: 0.8, }, { x: 0.5, y: 0.7, }, { x: 0.8, y: 0.3, }]
  ignore(
    fit(Clayton, data, options={
      lower: -0.8,
      upper: -0.1,
      tolerance: 1.0e-6,
      iterations: 80,
    }),
  )
}

///|
test "email reproduction Frank bounds across independence" {
  ignore(
    fit(
      Frank,
      [{ x: 0.2, y: 0.8, }, { x: 0.5, y: 0.7, }, { x: 0.8, y: 0.3, }],
      options={ lower: -10.0, upper: 10.0, tolerance: 1.0e-6, iterations: 80, },
    ),
  )
}

///|
test "email reproduction nonzero independent upper probability" {
  let u = 1.0 - 1.0e-10
  let v = 1.0 - 2.0e-10
  let expected = (1.0 - u) * (1.0 - v)
  let actual = independence().risk(u, v).upper_both
  assert_true(actual > 0.0)
  assert_true((actual / expected - 1.0).abs() < 1.0e-12)
}

///|
test "negative Clayton support density conditional tails and simulation" {
  let c = Copula::new(Clayton, -0.5)
  close(c.cdf(0.36, 0.64), 0.16, 1.0e-14)
  close(c.density(0.36, 0.64), 0.5 / (0.36 * 0.64).sqrt(), 1.0e-13)
  close(c.conditional(0.36, 0.64), 2.0 / 3.0, 1.0e-13)
  close(c.cdf(0.01, 0.01), 0.0, 0.0)
  close(c.density(0.01, 0.01), 0.0, 0.0)
  assert_true(c.log_density(0.01, 0.01) == -1.0 / 0.0)
  let (lo, hi) = c.tail_coefficients()
  assert_eq(lo, 0.0)
  assert_eq(hi, 0.0)
  for rotation in [R0, R90, R180, R270] {
    let c = Copula::new(Clayton, -0.3, rotation~)
    let generated = c.simulate(design_uniforms(61))
    let fit = fit(Clayton, generated, rotation~, options={
      lower: -0.49,
      upper: -0.01,
      tolerance: 1.0e-6,
      iterations: 100,
    })
    assert_true(fit.converged)
    assert_true(fit.model.theta < 0.0)
  }
}

///|
test "zero continuous limit and tiny parameters remain finite" {
  for family in [Clayton, Frank] {
    for theta in [0.0, -1.0e-200, 1.0e-200, -1.0e-14, 1.0e-14] {
      let c = Copula::new(family, theta)
      close(c.cdf(0.2, 0.7), 0.14, 1.0e-13)
      close(c.log_density(0.2, 0.7), 0.0, 1.0e-12)
      close(c.conditional(0.2, 0.7), 0.7, 1.0e-12)
      assert_true(c.risk(1.0 - 1.0e-10, 1.0 - 2.0e-10).upper_both > 0.0)
    }
  }
}

///|
test "countermonotonic endpoint is singular not a negative density" {
  let c = Copula::new(Clayton, -1.0)
  close(c.cdf(0.6, 0.7), 0.3, 1.0e-15)
  assert_eq(c.risk(0.6, 0.7).upper_both, 0.0)
  assert_true(
    try {
      ignore(c.density(0.6, 0.7))
      false
    } catch {
      CopulaError::InvalidInput(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(
        fit(
          Clayton,
          [{ x: 0.01, y: 0.01, }, { x: 0.02, y: 0.02, }, { x: 0.03, y: 0.03, }],
          options={
            lower: -0.9,
            upper: -0.8,
            tolerance: 1.0e-6,
            iterations: 80,
          },
        ),
      )
      false
    } catch {
      CopulaError::NumericalFailure(_) => true
      _ => false
    },
  )
}

///|
test "rare event return period and conditional exceedance remain nonzero" {
  let c = independence()
  let u = 1.0 - 1.0e-10
  let v = 1.0 - 2.0e-10
  let r = c.risk(u, v)
  close(c.conditional_exceedance(u, v), 1.0 - v, 1.0e-25)
  match return_period(r.upper_both, 1.0) {
    Some(x) => assert_true((x * r.upper_both - 1.0).abs() < 1.0e-14)
    None => fail("nonzero probability must not yield infinite waiting time")
  }
}

///|
test "singular rotated tails and near independent Gumbel coefficient" {
  for rotation in [R90, R270] {
    let (l, u) = Copula::new(Clayton, -1.0, rotation~).tail_coefficients()
    assert_eq(l, 1.0)
    assert_eq(u, 1.0)
  }
  let (_, u) = Copula::new(Gumbel, 1.0 + 1.0e-14).tail_coefficients()
  assert_true(u > 0.0)
  close(u / 1.0e-14, 1.3851861631285, 0.01)
}

///|
test "singular countermonotonic tiny strip mass is not lost to reflection" {
  for rotation in [R0, R180] {
    let c = Copula::new(Clayton, -1.0, rotation~)
    assert_eq(c.rectangle(1.0 - 1.0e-10, 1.0, 0.0, 1.0e-40), 1.0e-40)
    assert_eq(c.rectangle(0.0, 1.0, 0.0, 1.0e-40), 1.0e-40)
  }
  for rotation in [R90, R270] {
    assert_eq(
      Copula::new(Clayton, -1.0, rotation~).rectangle(
        0.0, 1.0e-40, 0.0, 2.0e-40,
      ),
      1.0e-40,
    )
  }
}
