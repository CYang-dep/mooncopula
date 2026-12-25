///|
/// Exact finite-sample concordance counts, including coordinate-specific ties.
#derive(Debug)
pub struct Concordance {
  concordant : Int32
  discordant : Int32
  x_only_ties : Int32
  y_only_ties : Int32
  both_ties : Int32
  tau_b : Double
}

///|
pub extend Concordance with @debug.Debug::{to_repr}

///|
/// Kendall tau-b; fails when either coordinate is constant.
pub fn concordance(data : Array[Pair]) -> Concordance raise CopulaError {
  validate_pairs(data, 2)
  let mut concordant = 0
  let mut discordant = 0
  let mut x_only_ties = 0
  let mut y_only_ties = 0
  let mut both_ties = 0
  for i in 0..<data.length() {
    for j in 0..<i {
      let dx = data[i].x.compare(data[j].x)
      let dy = data[i].y.compare(data[j].y)
      if dx == 0 && dy == 0 {
        both_ties = both_ties + 1
      } else if dx == 0 {
        x_only_ties = x_only_ties + 1
      } else if dy == 0 {
        y_only_ties = y_only_ties + 1
      } else if dx == dy {
        concordant = concordant + 1
      } else {
        discordant = discordant + 1
      }
    }
  }
  let untied = concordant + discordant
  let denominator = ((untied + x_only_ties).to_double() *
  (untied + y_only_ties).to_double()).sqrt()
  if denominator == 0.0 {
    raise InvalidInput("tau-b undefined for constant coordinate")
  }
  {
    concordant,
    discordant,
    x_only_ties,
    y_only_ties,
    both_ties,
    tau_b: (concordant - discordant).to_double() / denominator,
  }
}

///|
/// Spearman rho is Pearson correlation of midranks, including tied data.
pub fn spearman(data : Array[Pair]) -> Double raise CopulaError {
  validate_pairs(data, 2)
  let x = rank_values(data.map(fn(p) { p.x }), Midrank, false)
  let y = rank_values(data.map(fn(p) { p.y }), Midrank, false)
  // Midranks preserve the sum 1 + ... + n. At n <= 4096, all three
  // sums of quarter-integers are exactly representable in binary64.
  let center = (data.length() + 1).to_double() / 2.0
  let mut xx = 0.0
  let mut yy = 0.0
  let mut xy = 0.0
  for i in 0..<data.length() {
    let dx = x[i] - center
    let dy = y[i] - center
    xx = xx + dx * dx
    yy = yy + dy * dy
    xy = xy + dx * dy
  }
  if xx == 0.0 || yy == 0.0 {
    raise InvalidInput("rho undefined for constant coordinate")
  }
  if xx == yy {
    xy / xx
  } else {
    xy / (xx * yy).sqrt()
  }
}

///|
/// Finite-threshold tail probabilities, not asymptotic tail estimates.
#derive(Debug)
pub struct TailDiagnostic {
  threshold : Double
  lower_joint : Double
  upper_joint : Double
  lower_coefficient : Double
  upper_coefficient : Double
  observations : Int32
}

///|
pub extend TailDiagnostic with @debug.Debug::{to_repr}

///|
/// threshold in (0,0.5]; lower uses <=q, upper uses >1-q.
pub fn empirical_tails(
  data : Array[Pair],
  threshold : Double,
) -> TailDiagnostic raise CopulaError {
  validate_uniforms(data, 2)
  interior(threshold, "tail threshold")
  if threshold > 0.5 {
    raise InvalidInput("tail threshold exceeds 0.5")
  }
  let mut lower = 0
  let mut upper = 0
  for p in data {
    if p.x <= threshold && p.y <= threshold {
      lower = lower + 1
    }
    if p.x > 1.0 - threshold && p.y > 1.0 - threshold {
      upper = upper + 1
    }
  }
  let lower_joint = lower.to_double() / data.length().to_double()
  let upper_joint = upper.to_double() / data.length().to_double()
  let lower_coefficient = lower_joint / threshold
  let upper_coefficient = upper_joint / threshold
  if lower_coefficient.is_inf() || upper_coefficient.is_inf() {
    raise NumericalFailure("empirical tail coefficient overflow")
  }
  {
    threshold,
    lower_joint,
    upper_joint,
    lower_coefficient,
    upper_coefficient,
    observations: data.length(),
  }
}
