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

///|
/// C(x,x)/x² tends to theta/(1-exp(-theta)); x² is still normal.
test "S14: Frank keeps tiny joint mass in all orientations" {
  for theta in [1.0e-8, -1.0e-8] {
    for rotation in [R0, R90, R180, R270] {
      let c = Copula::new(Frank, theta, rotation~)
      let k = if rotation is R0 || rotation is R180 { theta } else { -theta }
      for x in [1.5e-154, 1.8e-154, 1.0e-150] {
        let expected = x * x * (1.0 + 0.5 * k)
        for
          p in [
            c.cdf(x, x),
            c.risk(x, x).lower_both,
            c.rectangle(0.0, x, 0.0, x),
          ] {
          assert_true((p / expected - 1.0).abs() < 1.0e-13)
        }
      }
    }
  }
}

///|
/// H(v|1/2)/v has no linear term in theta for Frank.
test "S15: Frank conditional and mixed quadrants preserve tiny coordinates" {
  let v = 2.5e-308
  for theta in [-1.0e-8, 1.0e-8] {
    let c = Copula::new(Frank, theta)
    assert_true((c.conditional(0.5, v) / v - 1.0).abs() < 1.0e-13)
    let r = c.risk(0.5, v)
    assert_true((r.x_above_y_below / v - (0.5 - theta / 8.0)).abs() < 1.0e-13)
    assert_true((c.conditional(0.5, 1.0e-315) - 1.0e-315).abs() <= 5.0e-324)
  }
}

///|
/// Reflected Clayton at v=0 has slope (1+theta)*u^theta.
test "S16: reflected Clayton does not divide a rounded tiny product by theta" {
  let v = 2.5e-308
  for t in [-1.0e-12, 1.0e-12, 1.0e-9, -0.001] {
    let c = Copula::new(Clayton, t, rotation=R270)
    let p = @math.exp(-0.6931471805599453 * t)
    assert_true((c.conditional(0.5, v) / v - (1.0 + t) * p).abs() < 1.0e-13)
    assert_true((c.cdf(0.5, v) / v - 0.5 * p).abs() < 1.0e-13)
    let r = c.risk(0.5, v)
    assert_true((r.x_above_y_below / v - (1.0 - 0.5 * p)).abs() < 1.0e-13)
    let upper = Copula::new(Clayton, t, rotation=R180)
    assert_true(
      (upper.cdf(1.5e-154, 1.5e-154) / 2.25e-308 - (1.0 + t)).abs() < 1.0e-13,
    )
  }
}

///|
/// Direct derivative of Gumbel at 2304-bit precision, then rounded to binary64.
test "S17: Gumbel conditional survival scales before rounding subnormals" {
  let c = Copula::new(Gumbel, 10.0, rotation=R270)
  let h = c.conditional(1.0e-30, 1.0e-30)
  assert_true((h - 3.156146e-318).abs() <= 5.0e-324)
  let other = Copula::new(Gumbel, 1.01, rotation=R270)
  assert_true(
    (other.conditional(1.0e-315, 1.0e-310) - 7.363416247e-314).abs() <= 1.0e-323,
  )
}

///|
test "S18: scale the Clayton conditional slope before rounding to subnormal" {
  for rotation in [R180, R270] {
    let c = Copula::new(Clayton, 30.0, rotation~)
    let expected = 2.5e-308 * (31.0 / 1073741824.0)
    assert_true((c.conditional(0.5, 2.5e-308) - expected).abs() <= 5.0e-324)
  }
}

///|
/// 2304-bit reference: the support itself can be smaller than min positive
/// binary64, yet H and log density must not be treated as outside support.
test "S19: support and reflected derivatives for the least positive input" {
  let x = 5.0e-324
  let root = Copula::new(Clayton, -0.5, rotation=R270)
  assert_true(
    (root.conditional(x, x) / 1.1113793747425387e-162 - 1.0).abs() < 1.0e-13,
  )
  let c = Copula::new(Clayton, -0.975, rotation=R270)
  assert_true(
    (c.conditional(x, x) / 2.0667342029975346e-10 - 1.0).abs() < 1.0e-12,
  )
  for
    (rotation, expected) in [
      (R90, 0.999999992368454),
      (R270, 1.8714462746248513e-10),
    ] {
    let near = Copula::new(Clayton, -0.99999999999, rotation~)
    assert_true((near.log_density(x, x) - 737.8260971729267).abs() < 1.0e-10)
    assert_true((near.conditional(x, x) / expected - 1.0).abs() < 1.0e-11)
  }
}

///|
test "S20: grid RMS does not square away the only nonzero residual" {
  let obs : Array[Pair] = [{ x: 0.25, y: 0.25, }, { x: 0.75, y: 0.75, }]
  let grid : Array[Pair] = [{ x: 2.0e-200, y: 0.5, }, { x: 0.0, y: 1.0, }]
  let g = independence().grid_diagnostic(obs, grid)
  assert_eq(g.maximum_absolute, 1.0e-200)
  assert_true(
    (g.root_mean_square / 1.0e-200 - 0.7071067811865476).abs() < 1.0e-14,
  )
  let small = independence().grid_diagnostic(obs, [{ x: 3.6e-162, y: 0.5, }])
  assert_eq(small.sample_scaled_mean_square, 5.0e-324)
}

///|
/// With theta=1, the Clayton density on a tiny diagonal cell is
/// 2uv/(u+v-uv)^3, within 1e-9 relative error of 1/(4*x) here.
test "S21: tiny rectangle area underflows before multiplication by density" {
  let c = Copula::new(Clayton, 1.0)
  for x in [1.0e-151, 1.0e-180] {
    let y = x * 1.0000000001
    let width = y - x
    let expected = width * (width / x) / 4.0
    assert_true((c.rectangle(x, y, x, y) / expected - 1.0).abs() < 1.0e-9)
  }
}

///|
/// 540-digit evaluation of the rotated joint survival divided by P(U>u).
/// Rounding that numerator first can lose the entire conditional event.
test "S22: conditional exceedance normalizes before rounding tiny joint mass" {
  let u = 1.0 - 2.220446049250313e-16
  let v = 1.0 - 2.842170943040401e-14
  let c = Copula::new(Clayton, 20.0, rotation=R90)
  assert_true(
    (c.conditional_exceedance(u, 0.5) / 4.45014347302282e-309 - 1.0).abs() <
    1.0e-11,
  )
  let g = Copula::new(Gumbel, 20.0, rotation=R90)
  assert_true(
    (g.conditional_exceedance(u, v) / 1.5567777569931425e-302 - 1.0).abs() <
    1.0e-11,
  )
  let transposed = Copula::new(Gumbel, 20.0, rotation=R270)
  assert_true(
    (transposed.conditional_exceedance(v, u) / 1.2162326226508926e-304 - 1.0).abs() <
    1.0e-11,
  )
  let z = 1.0 - 8.881784197001252e-16
  let negative = Copula::new(Clayton, -0.01999999, rotation=R180)
  assert_true(
    (negative.conditional_exceedance(z, z) / 1.0992976831764163e-308 - 1.0).abs() <
    1.0e-10,
  )
}

///|
test "S23: a negative minimum is not an empty uniform sample policy" {
  validate_uniforms([], 0)
  let invalid = try {
    validate_uniforms([], -1)
    false
  } catch {
    InvalidInput(_) => true
    _ => false
  }
  assert_true(invalid)
  validate_uniforms([{ x: 0.1, y: 0.9, }], 1)
}

///|
test "S24: perfect rank correlation stays in range, including residuals and ties" {
  for n in [10, 4096] {
    let data : Array[Pair] = Array::makei(n, fn(i) {
      { x: i.to_double(), y: (n - i).to_double(), }
    })
    let rho = spearman(data)
    assert_eq(rho, -1.0)
    assert_eq(
      independence().residual_diagnostic(pseudo_observations(data)).residual_spearman,
      -1.0,
    )
    let tied : Array[Pair] = data.map(fn(p) {
      let a = (p.x.to_int() / 3).to_double()
      { x: a, y: -a, }
    })
    assert_eq(spearman(tied), -1.0)
    assert_eq(spearman(tied.map(fn(p) { { x: p.x, y: p.x, } })), 1.0)
  }
}

///|
test "S25: subnormal Clayton roots and the two sides of a reflected support edge" {
  let c = Copula::new(Clayton, -0.5, rotation=R90)
  let x = 1.235218714e-315
  assert_eq(c.conditional(x, x), 3.5145678451235484e-158)
  let lo = 7.029135690247096e-158
  let hi = 7.0291356902470976e-158
  assert_true(
    (c.conditional(lo, x) / 4.557246666517101e-174 - 1.0).abs() < 1.0e-12,
  )
  assert_eq(c.conditional(hi, x), 0.0)
  assert_eq(c.log_density(hi, x), -1.0 / 0.0)
}

///|
test "S26: reflected power difference below binary64 retains a finite log and conditionals" {
  let x = 2.2250738585072014e-308
  let y = 2.2250738742917964e-308
  let a = Copula::new(Clayton, -0.99999999999, rotation=R90)
  let b = Copula::new(Clayton, -0.99999999999, rotation=R270)
  close(a.log_density(y, x), 718.914147030551, 1.0e-10)
  close(b.log_density(x, y), 718.914147030551, 1.0e-10)
  close(a.conditional(y, x), 0.9999999925575735, 1.0e-13)
  assert_true(
    (b.conditional(x, y) / 3.584616740578209e-10 - 1.0).abs() < 1.0e-11,
  )
  let m = Copula::new(Clayton, -0.75, rotation=R90)
  assert_true(
    (m.conditional(4.418524111789418e-243, 5.0e-324) / 7.511735270566356e-87 -
    1.0).abs() <
    1.0e-10,
  )
}

///|
test "S27: reflected support subtraction near but above the subnormal regime" {
  let c = Copula::new(Clayton, -0.11, rotation=R90)
  let gap = 1.22632989326447e-12
  close(c.log_density(gap, 1.0e-117), -228.88964694941575, 1.0e-10)
  assert_true(
    (c.conditional(gap, 1.0e-117) / 6.584318133101653e-233 - 1.0).abs() <
    1.0e-10,
  )
  let near = Copula::new(Clayton, -0.03125, rotation=R90)
  assert_true(
    (near.conditional(0.9802905049806429, 1.0e-30) / 8.658500977436246e-212 -
    1.0).abs() <
    1.0e-10,
  )
  let edge = Copula::new(Clayton, -0.99, rotation=R90)
  close(
    edge.conditional(1.3012621734273235e-11, 1.0e-11),
    0.5327148117043021,
    1.0e-12,
  )
}

///|
/// For theta=1 the exact conditional at k/n is (k/(k+u*(n-k)))^2.
/// Check both neighbours of the jump; a fuzzy comparison cannot pass.
test "Clayton scenarios compare against the rational empirical step" {
  for
    (n, j, x, q, left, right) in [
      (43, 11, 0.34375, 0.25, 0.24999999999999997, 0.25000000000000006),
      (15, 1, 0.5, 0.015625, 0.015624999999999998, 0.015625000000000003),
      (101, 37, 0.578125, 0.25, 0.24999999999999997, 0.25000000000000006),
    ] {
    let raw : Array[Pair] = Array::makei(n, fn(i) {
      let z = (i + 1).to_double()
      { x: z, y: z, }
    })
    for rotation in [R0, R90, R180, R270] {
      let c = Copula::new(Clayton, 1.0, rotation~)
      let u = if rotation is R90 || rotation is R180 { 1.0 - x } else { x }
      let (k, lo, mid, hi) = if rotation is R180 || rotation is R270 {
        let p = 1.0 - q
        (n - j, p - 1.1102230246251565e-16, p, p + 1.1102230246251565e-16)
      } else {
        (j, left, q, right)
      }
      let out = c.scenarios(raw, [lo, mid, hi].map(fn(y) { { x: u, y, } }))
      assert_eq(out[0].y, k.to_double())
      assert_eq(out[1].y, k.to_double())
      assert_eq(out[2].y, (k + 1).to_double())
    }
  }
}

///|
/// Four CDF corners evaluated at 410 decimal digits, starting from the
/// exact binary64 endpoints (not the rounded decimal strings).
test "Gumbel rectangle preserves offsets between adjacent upper floats" {
  for
    (theta, expected) in [
      (3.0, 2.582207962345106e-57),
      (5.0, 3.0674659018261317e-88),
      (10.0, 1.102016672426044e-165),
      (15.0, 3.760380737423888e-243),
      (19.0, 3.977485062778487e-305),
    ] {
    let c = Copula::new(Gumbel, theta)
    let a = 0.9999999999999998
    let b = 0.9999999999999999
    for
      mass in [
        c.rectangle(a, b, 0.5, 0.5000000001),
        c.rectangle(0.5, 0.5000000001, a, b),
      ] {
      assert_true((mass / expected - 1.0).abs() < 1.0e-8)
    }
  }
}

///|
test "quadrature accepts a closed rectangle ending at one" {
  let a = 0.9999999999999999
  let c = Copula::new(Clayton, 1.0)
  let p = c.rectangle(a, 1.0, 0.5, 0.500000001)
  assert_true((p / 1.110222994336128e-25 - 1.0).abs() < 1.0e-10)
  for (family, t) in [(Clayton, -0.5), (Frank, 2.0), (Gumbel, 2.0)] {
    let base = Copula::new(family, t)
    let mirror = Copula::new(family, t, rotation=R90)
    let mass = mirror.rectangle(0.0, 1.0 - a, 0.5, 0.500000001)
    assert_true(mass > 0.0)
    assert_true(
      (base.rectangle(a, 1.0, 0.5, 0.500000001) / mass - 1.0).abs() < 1.0e-8,
    )
  }
}

///|
/// At u=1/16 and k/n=2/3, the conditional is 4*sqrt(2/3)-3.
test "Clayton square-root steps distinguish adjacent probabilities" {
  let raw : Array[Pair] = Array::makei(3, fn(i) {
    let z = (i + 1).to_double()
    { x: z, y: z, }
  })
  for (rotation, x) in [(R0, 0.0625), (R90, 0.9375)] {
    let c = Copula::new(Clayton, -0.5, rotation~)
    let result = c.scenarios(raw, [
      { x, y: 0.2659863237109041, },
      { x, y: 0.26598632371090414, },
    ])
    assert_eq(result[0].y, 2.0)
    assert_eq(result[1].y, 3.0)
  }
}

///|
/// The four small quadrant probabilities still lose significant digits
/// when divided differences just clear the old cancellation threshold.
test "Gumbel thin tails use quadrature before corner differences lose accuracy" {
  let h = 1.1102230246251565e-16
  let c = Copula::new(Gumbel, 15.0)
  let p = c.rectangle(1.0 - 101.0 * h, 1.0 - 100.0 * h, 0.5, 0.50000001)
  assert_true((p / 1.8472995432226754e-216 - 1.0).abs() < 1.0e-8)
}

///|
test "singular half-grid preserves the lost low bit through risk and calibration" {
  let x = 0.49999999999999994
  let gap = 0.5 - x
  let data : Array[Pair] = [
    { x, y: 0.25, },
    { x: 0.5, y: 0.5, },
    { x: 0.75, y: 0.8, },
  ]
  for rotation in [R0, R180] {
    let m = Copula::new(Clayton, -1.0, rotation~)
    assert_eq(m.conditional(x, 0.5), 0.0)
    let z = m.inverse_conditional(x, 0.4)
    assert_eq(z.value, 0.5000000000000001)
    assert_eq(m.conditional(x, z.value), 1.0)
    for (a, b, want) in [(0.5, x, gap), (x, 0.5, gap), (x, x, 2.0 * gap)] {
      let upper = m.risk(a, b).upper_both
      assert_eq(upper, want)
      assert_eq(m.rectangle(a, 1.0, b, 1.0), want)
      assert_eq(
        m.calibration_curve(data, [{ x: a, y: b, }], UpperBoth)[0].forecast,
        want,
      )
      assert_true(return_period(upper, 1.0) is Some(_))
    }
  }
}

///|
/// 130-digit reference, using the exact binary input rather than decimal 0.5.
test "negative Clayton rejects observations beyond support near minus one" {
  let x = 0.49999999999999994
  for
    (t, y) in [
      (-0.9999999999999999, x),
      (-0.9999999999999998, 0.4999999999999999),
    ] {
    let m = Copula::new(Clayton, t)
    assert_eq(m.cdf(x, y), 0.0)
    assert_eq(m.conditional(x, y), 0.0)
    assert_eq(m.density(x, y), 0.0)
    assert_eq(m.log_density(x, y), -1.0 / 0.0)
    assert_eq(m.risk(x, y).upper_both, 0.5 - x + (0.5 - y))
    let data : Array[Pair] = [
      { x, y, },
      { x: 0.75, y: 0.5, },
      { x: 0.5, y: 0.75, },
    ]
    assert_eq(m.log_likelihood(data), -1.0 / 0.0)
    let options : FitOptions = {
      lower: t,
      upper: t,
      iterations: 80,
      tolerance: 1.0e-6,
    }
    let rejected = try {
      ignore(fit(Clayton, data, options~))
      false
    } catch {
      NumericalFailure(_) => true
      _ => false
    }
    assert_true(rejected)
  }
  let m = Copula::new(Clayton, -0.9999999999999999)
  assert_true((m.cdf(0.5, x) / 2.1443644699908286e-17 - 1.0).abs() < 1.0e-12)
  assert_eq(m.risk(0.5, x).upper_both, m.risk(x, 0.5).upper_both)
}
