///|
/// Positive control; equality at a dyadic step has no inversion error here.
test "control: independence inverse at an exact bisection point" {
  let inverse = independence().inverse_conditional(0.5, 0.75)
  assert_eq(inverse.value, 0.75)
}

///|
/// Positive control; ordinary negative Clayton value on support.
test "control: Clayton conditional at an ordinary point" {
  let c = Copula::new(Clayton, -0.5)
  assert_true((c.conditional(0.36, 0.64) - 2.0 / 3.0).abs() < 1.0e-13)
}

///|
/// B1: independent scenario generation must leave the supplied uniforms unchanged in law AND under this inverse map.
test "B1: preserve lifetime at the third of five steps" {
  let data : Array[Pair] = [10.0, 20.0, 30.0, 400.0, 500.0].map(fn(y) {
    { x: y, y, }
  })
  let result = independence().scenarios(data, [{ x: 0.5, y: 0.6, }])
  assert_eq(result[0].y, 30.0)
}

///|
/// B2: support is sqrt(u)+sqrt(v)>1. A small residual alone is insufficient.
test "B2: negative Clayton does not generate impossible points" {
  let c = Copula::new(Clayton, -0.5)
  let out = c.simulate([{ x: 0.04, y: 1.0e-12, }])
  assert_true(out[0].y > 0.64 && (out[0].y - 0.64000000000032).abs() < 1.0e-9)
}

///|
/// B3: use the model's own CDF as the quantile input.
test "B3: empirical step round trip at seven of twenty-five" {
  let m = EmpiricalMargin::new(Array::makei(25, fn(i) { (i + 1).to_double() }))
  assert_eq(m.quantile(m.cdf(7.0)), 7.0)
}

///|
/// B4: compare against 100-digit arithmetic on the exact binary64 inputs.
test "B4: rotated negative Clayton on-support conditional and rectangle" {
  let c = Copula::new(Clayton, -0.99, rotation=R90)
  let x = 6.0e-17
  let h = c.conditional(x, x)
  let mass = c.rectangle(0.0, x, 0.0, x)
  assert_true((h - 0.6803987045703854).abs() < 1.0e-7)
  assert_true((mass / 4.110496034865835e-17 - 1.0).abs() < 1.0e-7)
}

///|
/// B5: the exact centre follows from Frank symmetry. The unrotated conditional is smooth and regular here.
test "B5: near-independent Frank at the symmetry centre" {
  let c = Copula::new(Frank, 1.0e-8)
  assert_true((c.conditional(0.5, 0.5) - 0.5).abs() < 1.0e-10)
  assert_true(
    (c.conditional(0.2, 0.999999999999) - 0.999999999999).abs() < 1.0e-10,
  )
}

///|
/// B6: the two integers are distinct and exactly representable; the sample SD is sqrt(2).
test "B6: sample deviation should not depend on replicate order" {
  let x = 10000000000000000.0
  let y = 10000000000000002.0
  let a = sample_summary([x, y]).standard_deviation
  let b = sample_summary([y, x]).standard_deviation
  assert_true(
    (a - 2.0.sqrt()).abs() < 1.0e-12 && (b - 2.0.sqrt()).abs() < 1.0e-12,
  )
}

///|
test "empirical steps preserve adjacent probabilities and tied observations" {
  let m = EmpiricalMargin::new([1.0, 2.0, 2.0, 4.0, 5.0])
  assert_eq(m.quantile(0.5999999999999999), 2.0)
  assert_eq(m.quantile(0.6), 2.0)
  assert_eq(m.quantile(0.6000000000000001), 4.0)
  for n in [25, 100, 365, 4096] {
    let s = EmpiricalMargin::new(Array::makei(n, fn(i) { i.to_double() }))
    for i in 0..<n {
      assert_eq(s.quantile(s.cdf(i.to_double())), i.to_double())
    }
  }
}

///|
test "conditional step is selected in probability space on either side of a jump" {
  let c = Copula::new(Clayton, 1.0)
  let data : Array[Pair] = [10.0, 20.0, 30.0, 400.0, 500.0].map(fn(y) {
    { x: y, y, }
  })
  // For u=1/2, H(3/5)=(3/4)^2. A tiny residual can cross the jump.
  let out = c.scenarios(
    data,
    [0.562499999999, 0.562500000001].map(fn(q) { { x: 0.5, y: q, } }),
  )
  assert_eq(out[0].y, 30.0)
  assert_eq(out[1].y, 400.0)
}

///|
test "open tail simulation stays inside negative Clayton support for all rotations" {
  for rot in [R0, R90, R180, R270] {
    let c = Copula::new(Clayton, -0.5, rotation=rot)
    let u = if rot is R90 || rot is R180 { 0.96 } else { 0.04 }
    let flip = rot is R180 || rot is R270
    for p in [1.0e-12, 1.0e-10, 1.0e-8] {
      let q = if flip { 1.0 - p } else { p }
      let v = c.simulate([{ x: u, y: q, }])[0].y
      assert_true(c.density(u, v) > 0.0)
      close(
        if flip {
          1.0 - v
        } else {
          v
        },
        (0.8 + 0.2 * p) * (0.8 + 0.2 * p),
        2.0e-14,
      )
    }
  }
}

///|
test "singular step is not a continuous inverse even at tiny open q" {
  let c = Copula::new(Clayton, -1.0)
  for q in [1.0e-12, 0.5, 1.0 - 1.0e-12] {
    let rejected = try {
      ignore(c.simulate([{ x: 0.2, y: q, }]))
      false
    } catch {
      NumericalFailure(_) => true
      _ => false
    }
    assert_true(rejected)
  }
}

///|
test "Clayton reflected corner density and quadrant mass use exact complements" {
  let c = Copula::new(Clayton, -0.99, rotation=R90)
  let x = 6.0e-17
  close(c.density(x, x) / 355957080436438.06, 1.0, 1.0e-11)
  let q = c.risk(x, x)
  close((q.lower_both + q.x_above_y_below) / x, 1.0, 1.0e-12)
  close(c.rectangle(0.0, x, 0.0, x) / 4.110496034865835e-17, 1.0, 1.0e-11)
}

///|
test "Clayton near countermonotonic limit has equal joint tails at the centre" {
  let c = Copula::new(Clayton, -0.99999999)
  let risk = c.risk(0.5, 0.5)
  close(risk.upper_both / risk.lower_both, 1.0, 1.0e-12)
}

///|
test "Frank continuity at both signs and its conditional median across rotations" {
  for
    t in [
      -30.0, -1.0, -1.0001e-8, -1.0e-8, -0.999e-8, 0.999e-8, 1.0e-8, 1.0001e-8, 1.0,
      30.0,
    ] {
    for rot in [R0, R90, R180, R270] {
      let c = Copula::new(Frank, t, rotation=rot)
      assert_eq(c.conditional(0.5, 0.5), 0.5)
      let h = c.conditional(0.2, 0.999999999999)
      assert_true(h >= 0.0 && h <= 1.0)
      if t.abs() < 1.0e-6 {
        close(h, 0.999999999999, 1.0e-14)
      }
    }
  }
}

///|
test "sample deviation rescales before squaring and preserves small centred differences" {
  for
    (a, b) in [
      (1.0e-200, 2.0e-200),
      (1.0, 1.0000000000000002),
      (-1.0e308, 1.0e308),
    ] {
    let sd = sample_summary([a, b]).standard_deviation
    close(sd / ((b / 2.0 - a / 2.0) * 2.0.sqrt()), 1.0, 1.0e-14)
    assert_eq(sd, sample_summary([b, a]).standard_deviation)
  }
  let x = 0.9999999999999999
  close(
    uniform_diagnostic([x, 1.0]).variance / ((1.0 - x) * (1.0 - x) / 4.0),
    1.0,
    1.0e-14,
  )
}

///|
test "Wilson endpoints contain the observed probability exactly" {
  for n in [1, 3, 10, 97, 4096] {
    assert_eq(wilson_interval(0, n).lower, 0.0)
    assert_eq(wilson_interval(n, n).upper, 1.0)
  }
}

///|
test "constant rank margins cannot identify a fitted dependence parameter" {
  let raw : Array[Pair] = [
    { x: 1.0, y: 3.0, },
    { x: 2.0, y: 1.0, },
    { x: 3.0, y: 2.0, },
  ]
  for plan in [[0, 0, 0], [2, 2, 2]] {
    let rejected = try {
      ignore(bootstrap_raw(Gumbel, raw, [[0, 1, 2], plan], { x: 0.9, y: 0.9, }))
      false
    } catch {
      InvalidInput(_) => true
      _ => false
    }
    assert_true(rejected)
  }
  let flat = raw.map(fn(p) { { x: 0.5, y: p.y / 4.0, } })
  let rejected = try {
    ignore(compare_models(standard_candidates(), flat))
    false
  } catch {
    InvalidInput(_) => true
    _ => false
  }
  assert_true(rejected)
  assert_eq(fit(Independence, flat).model.theta, 0.0)
}

///|
test "near-independent Gumbel survival increment is significant for tiny cells" {
  let c = Copula::new(Gumbel, 1.000000000001, rotation=R180)
  close(c.cdf(1.0e-16, 1.0e-15) / 3.3522949764263647e-28, 1.0, 1.0e-10)
  close(c.cdf(1.0e-20, 1.0e-20) / 1.386417613494023e-32, 1.0, 1.0e-10)
}

///|
test "checkerboard preserves small cells and margins without phantom rank mass" {
  for n in [2, 24, 25, 100, 365] {
    let raw : Array[Pair] = Array::makei(n, fn(i) {
      { x: i.to_double(), y: i.to_double(), }
    })
    let x = 1.0e-20
    close(checkerboard_cdf(raw, x, 1.0) / x, 1.0, 1.0e-12)
    close(checkerboard_cdf(raw, x, x) / (x * x * n.to_double()), 1.0, 1.0e-12)
  }
}

///|
test "conditional scenario at the exact Clayton rational threshold" {
  let data : Array[Pair] = [10.0, 20.0, 30.0, 400.0, 500.0].map(fn(y) {
    { x: y, y, }
  })
  let c = Copula::new(Clayton, 1.0)
  let out = c.scenarios(data, [{ x: 0.5, y: 0.5625, }])
  assert_eq(out[0].y, 30.0)
}

///|
test "conditional generalized inverse returns the singular atom, not a plateau" {
  for rotation in [R0, R90, R180, R270] {
    let c = Copula::new(Clayton, -1.0, rotation~)
    for u in [0.125, 0.25, 0.8, 0.999999999999] {
      let atom = match rotation {
        R0 | R180 => 1.0 - u
        R90 | R270 => u
      }
      for q in [1.0e-12, 0.3, 0.5, 0.92, 1.0 - 1.0e-12] {
        let inv = c.inverse_conditional(u, q)
        assert_eq(inv.value, atom)
        assert_eq(inv.residual, (c.conditional(u, inv.value) - q).abs())
        assert_eq(inv.residual, 1.0 - q)
      }
    }
  }
}
