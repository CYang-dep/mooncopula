///|
/// With theta=2, H(1/7 | 1/4) = (1 + 48/16)^(-3/2) = 1/8.
/// Keep the actual lifetime units, including ties and unsorted observations.
test "scenarios do not skip the first lifetime at a rational grid point" {
  let c = Copula::new(Clayton, 2.0)
  for
    ys in [
      [130.0, 200.0, 210.0, 360.0, 410.0, 470.0, 520.0],
      [520.0, 200.0, 200.0, 130.0, 470.0, 360.0, 410.0],
    ] {
    let raw : Array[Pair] = ys.map(fn(y) { { x: y, y, } })
    let out = c.scenarios(
      raw,
      [0.12499999999999999, 0.125, 0.12500000000000003].map(fn(y) {
        { x: 0.25, y, }
      }),
    )
    assert_eq(out[0].y, 130.0)
    assert_eq(out[1].y, 130.0)
    assert_eq(out[2].y, 200.0)
  }
}

///|
/// Independently constructed rational equalities. For t=1/m, choose rational
/// roots a=x^(1/m), b=v^(1/m); H=(b/(b+a*(1-b)))^(m+1).
/// For t=-1/m the analogous formula is ((a+b-1)/a)^(m-1).
test "scenarios separate both binary64 neighbours at rotated rational steps" {
  for
    (t, x, j, n, p) in [
      (2.0, 0.25, 1, 7, 0.125),
      (2.0, 0.75, 11, 19, 0.324951171875),
      (0.5, 0.25, 1, 225, 0.001953125),
      (0.5, 0.25, 18, 50, 0.421875),
      (0.25, 0.0625, 81, 625, 0.2373046875),
      (-0.25, 0.0625, 81, 256, 0.125),
    ] {
    let raw : Array[Pair] = Array::makei(n, fn(i) {
      { x: i.to_double(), y: (n - i).to_double(), }
    })
    for r in [R0, R90, R180, R270] {
      let u = if r is R90 || r is R180 { 1.0 - x } else { x }
      let (k, q) = if r is R180 || r is R270 {
        (n - j, 1.0 - p)
      } else {
        (j, p)
      }
      let bits = q.reinterpret_as_uint64()
      let out = Copula::new(Clayton, t, rotation=r).scenarios(
        raw,
        [
          (bits - 1UL).reinterpret_as_double(),
          q,
          (bits + 1UL).reinterpret_as_double(),
        ].map(fn(y) { { x: u, y, } }),
      )
      assert_eq(out[0].y, k.to_double())
      assert_eq(out[1].y, k.to_double())
      assert_eq(out[2].y, (k + 1).to_double())
    }
  }
}

///|
/// Non-rational steps bracketed by independent 140/220 digit evaluations
/// of the conditional CDF at exact k/n, plus Frank's exact center.
test "conditional scenarios separate adjacent inputs without rounding the grid" {
  for
    (family, t, rotation, x, n, k, lo, hi) in [
      (
        Clayton,
        -0.375,
        R0,
        0.6554909750982023,
        3,
        1,
        0.43204188259928494,
        0.432041882599285,
      ),
      (
        Clayton,
        0.75,
        R90,
        0.16814515229410723,
        3,
        1,
        0.1742545702670487,
        0.17425457026704871,
      ),
      (
        Frank,
        -29.0,
        R0,
        0.9622858486699826,
        7,
        6,
        0.9999999999529324,
        0.9999999999529325,
      ),
      (
        Gumbel,
        1.0000000000000002,
        R0,
        0.3739689076806087,
        13,
        4,
        0.3076923076923077,
        0.30769230769230776,
      ),
      (Frank, 5.0, R270, 0.5, 2, 1, 0.5, 0.5000000000000001),
    ] {
    let raw : Array[Pair] = Array::makei(n, fn(i) {
      { x: i.to_double(), y: (n - i).to_double(), }
    })
    let c = Copula::new(family, t, rotation~)
    let out = c.scenarios(raw, [{ x, y: lo, }, { x, y: hi, }])
    assert_eq(out[0].y, k.to_double())
    assert_eq(out[1].y, (k + 1).to_double())
  }
}

///|
/// 1 - nextDown(0.5) rounds to 0.5 even though the atom is above the grid.
test "singular scenarios retain the side of a reflected half-step" {
  let raw : Array[Pair] = [{ x: 1.0, y: 1.0, }, { x: 2.0, y: 2.0, }]
  let uniforms : Array[Pair] = [0.49999999999999994, 0.5, 0.5000000000000001].map(fn(
      x,
    ) {
      { x, y: 0.25, }
    },
  )
  for rotation in [R0, R90, R180, R270] {
    let out = Copula::new(Clayton, -1.0, rotation~).scenarios(raw, uniforms)
    let reverse = rotation is R0 || rotation is R180
    assert_eq(out[0].y, if reverse { 2.0 } else { 1.0 })
    assert_eq(out[1].y, 1.0)
    assert_eq(out[2].y, if reverse { 1.0 } else { 2.0 })
  }
}

///|
/// For w=5/8, the log coordinates at w^4 and w^3 form a 3-4-5 triangle.
/// H(w^3|w^4) = 4*w/5; H(w^4|w^3) = 3*w^2/5.
test "Gumbel exact empirical steps and both adjacent inputs" {
  for
    (n, j, x, p) in [
      (512, 125, 0.152587890625, 0.5),
      (4096, 625, 0.244140625, 0.234375),
    ] {
    let data : Array[Pair] = Array::makei(n, fn(i) {
      { x: (i + 1).to_double(), y: (n - i).to_double(), }
    })
    for r in [R0, R90, R180, R270] {
      let m = Copula::new(Gumbel, 2.0, rotation=r)
      let u = if r is R90 || r is R180 { 1.0 - x } else { x }
      let (k, q) = if r is R180 || r is R270 {
        (n - j, 1.0 - p)
      } else {
        (j, p)
      }
      let bits = q.reinterpret_as_uint64()
      let vals = m.scenarios(
        data,
        [
          (bits - 1UL).reinterpret_as_double(),
          q,
          (bits + 1UL).reinterpret_as_double(),
        ].map(fn(y) { { x: u, y, } }),
      )
      assert_eq(vals[0].y, k.to_double())
      assert_eq(vals[1].y, k.to_double())
      assert_eq(vals[2].y, (k + 1).to_double())
    }
  }
}
