///|
/// Public workflows at floating-point and statistical boundaries.
/// The three q values lie immediately below, on and immediately above the step.
test "S1: rotated Clayton chooses the first valid empirical step" {
  let c = Copula::new(Clayton, -0.5, rotation=R270)
  let raw : Array[Pair] = Array::makei(16, fn(i) {
    let z = (i + 1).to_double()
    { x: z, y: z, }
  })
  let a = c.scenarios(raw, [
    { x: 0.25, y: 0.49999999999999994, },
    { x: 0.25, y: 0.5, },
    { x: 0.25, y: 0.5000000000000001, },
  ])
  assert_eq(a[0].y, 7.0)
  assert_eq(a[1].y, 7.0)
  assert_eq(a[2].y, 8.0)
}

///|
test "S2: prespecified Frank theta has no free fitted coefficient" {
  let data : Array[Pair] = [
    { x: 0.2, y: 0.2, },
    { x: 0.5, y: 0.5, },
    { x: 0.8, y: 0.8, },
  ]
  let ranked = compare_models(
    [
      standard_candidates()[0],
      {
        label: "frank1",
        family: Frank,
        rotation: R0,
        options: { lower: 1.0, upper: 1.0, tolerance: 1.0e-6, iterations: 80, },
      },
    ],
    data,
  )
  assert_eq(ranked[0].label, "frank1")
  assert_true((ranked[0].fit.aic + 0.7028197174383999).abs() < 1.0e-12)
  assert_true((ranked[0].fit.bic + 0.7028197174383999).abs() < 1.0e-12)
}

///|
test "S3: sum overflow is not zero support in positive Clayton" {
  let c = Copula::new(Clayton, 30.0)
  let x = 5.36e-11
  assert_true((c.log_density(x, x) - 25.674059985198383).abs() < 1.0e-10)
  assert_true((c.density(x, x) / 141287122301.59338 - 1.0).abs() < 1.0e-10)
}

///|
test "S4: support classification on either side of exactly 1/16" {
  let c = Copula::new(Clayton, -0.5)
  assert_eq(c.density(0.06249999999999999, 0.5625), 0.0)
  assert_true(c.density(0.06250000000000001, 0.5625) > 2.66)
}

///|
/// Overflow must be explicit; do not truncate empirical ratios to one.
test "S5: an empirical coefficient overflow is reported" {
  let x = 1.0e-310
  let rejected = try {
    ignore(empirical_tails([{ x, y: x, }, { x: 0.6, y: 0.6, }], x))
    false
  } catch {
    NumericalFailure(_) => true
    _ => false
  }
  assert_true(rejected)
}

///|
test "S6: rotated Gumbel independence preserves upper mass" {
  let c = Copula::new(Gumbel, 1.0, rotation=R90)
  let r = c.risk(1.0e-310, 0.5)
  assert_eq(r.upper_both, 0.5)
  assert_eq(r.upper_either, 1.0)
}

///|
test "S7: percentile intervals stay ordered inside the observations" {
  let s = sample_summary([0.29, 0.29000000000000004])
  assert_true(s.lower <= s.median && s.median <= s.upper)
  let m = EmpiricalMargin::new([0.27, 0.2700000000000001])
  assert_true(m.linear_quantile(0.025) >= 0.27)
  for i in 1..<=1000 {
    let a = i.to_double() / 100.0
    let b = a + a * 1.2e-16
    for (lo, hi) in [(a, b), (-b, -a)] {
      let r = sample_summary([lo, hi])
      assert_true(
        lo <= r.lower &&
        r.lower <= r.median &&
        r.median <= r.upper &&
        r.upper <= hi,
      )
    }
  }
}

///|
test "S8: full strips are uniform, including subnormal and narrow widths" {
  for
    (family, t) in [
      (Gumbel, 2.0),
      (Clayton, -0.95),
      (Frank, 30.0),
      (Clayton, -1.0),
    ] {
    for rotation in [R0, R90, R180, R270] {
      let c = Copula::new(family, t, rotation~)
      for
        (a, b) in [
          (0.5, 0.5000000001),
          (0.01, 0.0100000000001),
          (0.0, 1.0e-310),
        ] {
        assert_eq(c.rectangle(a, b, 0.0, 1.0), b - a)
        assert_eq(c.rectangle(0.0, 1.0, a, b), b - a)
      }
    }
  }
}

///|
/// For equal tiny reflected coordinates, log c tends to
/// -log(x) + log(t-1) + (1/t-2) log(2), up to O(x).
test "S9: reflected Gumbel log density does not require a finite density" {
  for
    (t, expected) in [
      (1.25, 711.5833078503623),
      (2.0, 712.7616580573142),
      (20.0, 715.3941808052286),
    ] {
    let c = Copula::new(Gumbel, t, rotation=R180)
    assert_true((c.log_density(1.0e-310, 1.0e-310) - expected).abs() < 1.0e-9)
  }
}

///|
/// Independent Decimal powers with exact binary64 inputs, 100 digits.
test "S10: neighboring inputs across general negative Clayton support" {
  for
    (t, y, outside, inside, expected) in [
      (-0.25, 0.0625, 0.0625, 0.06250000000000001, 3.697785493223492e-32),
      (
        -0.125, 0.5625, 5.378144851312737e-10, 5.378144851312738e-10, 1.7871144371376417e-99,
      ),
      (
        -0.3, 0.5625, 0.002156443643483749, 0.0021564436434837494, 9.139046094816556e-22,
      ),
      (-0.6, 0.5625, 0.12847206513388618, 0.1284720651338862, 450837.7996942836),
      (
        -0.75, 0.5625, 0.24710747619953627, 0.2471074761995363, 58595530793.65811,
      ),
      (
        -0.95, 0.5625, 0.40234392344018294, 0.402343923440183, 311060330162077.44,
      ),
    ] {
    let c = Copula::new(Clayton, t)
    assert_eq(c.density(outside, y), 0.0)
    assert_true((c.density(inside, y) / expected - 1.0).abs() < 1.0e-9)
    assert_true(c.cdf(inside, y) > 0.0)
    assert_true(c.conditional(inside, y) > 0.0)
  }
}

///|
test "S11: mixed signs retain residuals before dividing by sample size" {
  assert_eq(sample_summary([-1.0e16, 2.0, 9999999999999998.0]).mean, 0.0)
  assert_eq(sample_summary([-1.0e16, 1.0, 9999999999999998.0]).mean, -1.0 / 3.0)
  assert_eq(
    sample_summary([-1.0e16, -9999999999999998.0, 1.0e16, 1.0e16]).mean,
    0.5,
  )
  assert_eq(sample_summary([-1.0e16, 1.0e-310, 1.0e16]).mean, 1.0e-310 / 3.0)
  assert_eq(
    sample_summary([-1.0e308, -1.0e308, 2.0, 1.0e308, 1.0e308]).mean,
    0.4,
  )
}

///|
/// H=(1/2)^(4-1) for a=(1/2)^4, b=(3/4)^4.
test "S12: exact higher root empirical steps include equality" {
  let raw : Array[Pair] = Array::makei(256, fn(i) {
    let z = (i + 1).to_double()
    { x: z, y: z, }
  })
  for
    (rotation, u, q, k) in [
      (R0, 0.0625, 0.125, 81.0),
      (R90, 0.9375, 0.125, 81.0),
      (R180, 0.9375, 0.875, 175.0),
      (R270, 0.0625, 0.875, 175.0),
    ] {
    let c = Copula::new(Clayton, -0.25, rotation~)
    assert_eq(c.conditional(u, k / 256.0), q)
    assert_eq(c.scenarios(raw, [{ x: u, y: q, }])[0].y, k)
  }
  let c = Copula::new(Clayton, -0.125)
  assert_eq(c.conditional(1.0 / 256.0, 6561.0 / 65536.0), 1.0 / 128.0)
}

///|
test "S12: tiny negative theta stays on the independent limit" {
  let c = Copula::new(Clayton, -5.0e-324)
  assert_true((c.conditional(0.875, 0.875) - 0.875).abs() < 1.0e-14)
}

///|
/// A small sum entirely of positive terms is not cancellation.
test "S13: reflected near-countermonotone diagonal keeps low tail mass" {
  for rotation in [R90, R270] {
    let c = Copula::new(Clayton, -0.99999999999, rotation~)
    let x = 6.0e-17
    assert_true((c.density(x, x) / 434568871170056.6 - 1.0).abs() < 1.0e-9)
    let r = c.risk(x, x)
    assert_true(
      (r.x_below_y_above / 2.301131416156805e-26 - 1.0).abs() < 1.0e-9,
    )
  }
}
