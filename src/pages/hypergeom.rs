use std::collections::HashMap;

use statrs::distribution::{DiscreteCDF, Hypergeometric};
use statrs::function::gamma::ln_gamma;

const EXACT_STIRLING_ERRORS: [f64; 31] = [
    0.0,
    0.1534264097200273452913848,
    0.0810614667953272582196702,
    0.0548141210519176538961390,
    0.0413406959554092940938221,
    0.03316287351993628748511048,
    0.02767792568499833914878929,
    0.02374616365629749597132920,
    0.02079067210376509311152277,
    0.01848845053267318523077934,
    0.01664469118982119216319487,
    0.01513497322191737887351255,
    0.01387612882307074799874573,
    0.01281046524292022692424986,
    0.01189670994589177009505572,
    0.01110455975820691732662991,
    0.010411265261972096497478567,
    0.009799416126158803298389475,
    0.009255462182712732917728637,
    0.008768700134139385462952823,
    0.008330563433362871256469318,
    0.007934114564314020547248100,
    0.007573675487951840794972024,
    0.007244554301320383179543912,
    0.006942840107209529865664152,
    0.006665247032707682442354394,
    0.006408994188004207068439631,
    0.006171712263039457647532867,
    0.005951370112758847735624416,
    0.005746216513010115682023589,
    0.0,
];

fn half_log_2_pi() -> f64 {
    0.5 * (2.0 * std::f64::consts::PI).ln()
}

fn stirling_error(z: f64) -> f64 {
    if z < 15.0 {
        let z2 = 2.0 * z;
        if z2.floor() == z2 && z2 >= 0.0 {
            let index = z2 as usize;
            if index < EXACT_STIRLING_ERRORS.len() {
                return EXACT_STIRLING_ERRORS[index];
            }
        }
        return ln_gamma(z + 1.0) - (z + 0.5) * z.ln() + z - half_log_2_pi();
    }
    let z2 = z * z;
    (0.08333333333333333
        - (0.002777777777777778
            - (0.0007936507936507937 - (0.0005952380952380953 - 0.0008417508417508417 / z2) / z2)
                / z2)
            / z2)
        / z
}

fn deviance_part(x: f64, mu: f64) -> f64 {
    if (x - mu).abs() < 0.1 * (x + mu) {
        let d = x - mu;
        let mut v = d / (x + mu);
        let mut s1 = v * d;
        let mut ej = 2.0 * x * v;
        v *= v;
        let mut j = 1u32;
        loop {
            ej *= v;
            let next = s1 + ej / (2 * j + 1) as f64;
            if next == s1 || j > 1_000_000 {
                break;
            }
            s1 = next;
            j += 1;
        }
        return s1;
    }
    x * (x / mu).ln() + mu - x
}

fn log_binomial_probability(x: u64, n: u64, p: f64, q: f64) -> f64 {
    let xf = x as f64;
    let nf = n as f64;
    if x == 0 {
        if p < 0.1 {
            return -deviance_part(nf, nf * q) - nf * p;
        }
        return nf * q.ln();
    }
    if x == n {
        if q < 0.1 {
            return -deviance_part(nf, nf * p) - nf * q;
        }
        return nf * p.ln();
    }
    let result = stirling_error(nf)
        - stirling_error(xf)
        - stirling_error(nf - xf)
        - deviance_part(xf, nf * p)
        - deviance_part(nf - xf, nf * q);
    let factor = (2.0 * std::f64::consts::PI * xf * (nf - xf)) / nf;
    result - 0.5 * factor.ln()
}

fn hypergeom_probability(x: u64, population: u64, successes: u64, sample: u64) -> f64 {
    let p = sample as f64 / population as f64;
    let q = (population - sample) as f64 / population as f64;
    (log_binomial_probability(x, successes, p, q)
        + log_binomial_probability(sample - x, population - successes, p, q)
        - log_binomial_probability(sample, population, p, q))
    .exp()
}

/// TBtools' `Enricher` p-value: `1 - CDF(X - 1)`, clamped at zero.
pub(crate) fn tbttools_hypergeom_pvalue(
    x: u64,
    population: u64,
    successes: u64,
    sample: u64,
) -> f64 {
    if x == 0 {
        return 1.0;
    }
    let lower = sample.saturating_sub(population - successes);
    let upper = successes.min(sample);
    if x - 1 < lower {
        return 1.0;
    }
    if x - 1 >= upper {
        return 0.0;
    }
    let mut cumulative = 0.0;
    for value in lower..x {
        cumulative += hypergeom_probability(value, population, successes, sample);
    }
    let p_value = 1.0 - cumulative;
    if p_value > 0.0 { p_value } else { 0.0 }
}

/// Stable hypergeometric survival function used by GO Enrichment.
pub(crate) fn hypergeom_survival(x: u64, population: u64, successes: u64, sample: u64) -> f64 {
    if x == 0 {
        return 1.0;
    }
    let Ok(distribution) = Hypergeometric::new(population, successes, sample) else {
        return 0.0;
    };
    distribution.sf(x - 1)
}

pub(crate) fn java_divide(numerator: f64, denominator: f64) -> f64 {
    if denominator == 0.0 {
        if numerator == 0.0 {
            return f64::NAN;
        }
        return if numerator > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        };
    }
    numerator / denominator
}

pub(crate) fn padjust(p_values: &[f64]) -> Vec<f64> {
    let mut ordered = p_values.to_vec();
    ordered.sort_by(|left, right| left.partial_cmp(right).unwrap_or(std::cmp::Ordering::Equal));
    let mut ranks: HashMap<u64, usize> = HashMap::new();
    for (index, value) in ordered.iter().enumerate() {
        let bits = if *value == 0.0 { 0 } else { value.to_bits() };
        ranks.entry(bits).or_insert(index + 1);
    }
    let total = p_values.len() as f64;
    p_values
        .iter()
        .map(|value| {
            let current = if *value >= 0.0 { *value } else { 0.0 };
            let bits = if current == 0.0 { 0 } else { current.to_bits() };
            let rank = ranks.get(&bits).copied().unwrap_or(1);
            let result = current * total / rank as f64;
            if result < 0.0 { 0.0 } else { result }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypergeometric_values_match_known_reference_values() {
        assert_eq!(tbttools_hypergeom_pvalue(0, 100, 20, 10), 1.0);
        assert_eq!(tbttools_hypergeom_pvalue(11, 100, 20, 10), 0.0);
        let p = tbttools_hypergeom_pvalue(5, 100, 20, 10);
        assert!((p - 0.025464546427043544).abs() < 1e-12, "{p}");
        let stable = hypergeom_survival(5, 100, 20, 10);
        assert!((stable - 0.025464546427043128).abs() < 1e-12, "{stable}");
    }

    #[test]
    fn bh_adjustment_uses_first_rank_for_duplicates() {
        let adjusted = padjust(&[0.01, 0.04, 0.01, 0.5]);
        assert_eq!(adjusted, vec![0.04, 0.05333333333333334, 0.04, 0.5]);
    }
}
