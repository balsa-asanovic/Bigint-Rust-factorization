//! Trial division.

use crate::{Error, Observer, Progress};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};

/// How often (in candidate divisors) to report progress and check for cancellation
const REPORT_EVERY: u64 = 1 << 16;

/// Complete factorization by dividing by 2 and then every odd d with d^2 <= n.
///
/// Stops as soon as what is left is prime (by a probable prime test), so a
/// prime input or a large last factor doesn't mean dividing up to its square
/// root. Otherwise progress is the divisor reached against the square root of
/// what is left, so two large factors make the remaining time (honestly)
/// enormous.
pub fn factorize(n: &BigUint, obs: &dyn Observer) -> Result<Vec<BigUint>, Error> {
    let mut factors = Vec::new();
    let mut m = n.clone();
    while !m.is_zero() && !m.bit(0) {
        factors.push(BigUint::from(2u32));
        m >>= 1;
    }

    let report = |d: u64, m: &BigUint| {
        obs.progress(&Progress {
            stage: "Trial division".into(),
            done: d as f64,
            total: Some(m.sqrt().to_f64().unwrap_or(f64::INFINITY)),
        });
    };

    let mut d: u64 = 3;
    let mut since_report = 0;
    let mut check_prime = true;
    while !m.is_one() {
        // Only worth testing again when m has changed
        if check_prime && crate::is_probable_prime(&m) {
            factors.push(m);
            return Ok(factors);
        }
        check_prime = false;
        // Once m fits in 64 bits, finish with machine arithmetic
        if let Some(small) = m.to_u64() {
            return finish_u64(small, d, factors, obs);
        }
        if (&m % d).is_zero() {
            factors.push(BigUint::from(d));
            m /= d;
            check_prime = true;
            continue;
        }
        d += 2;
        since_report += 1;
        if since_report == REPORT_EVERY {
            since_report = 0;
            if obs.cancelled() {
                return Err(Error::Cancelled);
            }
            report(d, &m);
        }
        if BigUint::from(d) * BigUint::from(d) > m {
            break;
        }
    }
    if !m.is_one() {
        factors.push(m);
    }
    Ok(factors)
}

/// The rest of trial division when what is left fits in a u64
fn finish_u64(mut m: u64, mut d: u64, mut factors: Vec<BigUint>, obs: &dyn Observer) -> Result<Vec<BigUint>, Error> {
    let mut since_report = 0;
    let mut check_prime = true;
    while (d as u128) * (d as u128) <= m as u128 {
        if check_prime && crate::is_probable_prime(&BigUint::from(m)) {
            break;
        }
        check_prime = false;
        if m % d == 0 {
            factors.push(BigUint::from(d));
            m /= d;
            check_prime = true;
            continue;
        }
        d += 2;
        since_report += 1;
        if since_report == REPORT_EVERY {
            since_report = 0;
            if obs.cancelled() {
                return Err(Error::Cancelled);
            }
            obs.progress(&Progress { stage: "Trial division".into(), done: d as f64, total: Some((m as f64).sqrt()) });
        }
    }
    if m > 1 {
        factors.push(BigUint::from(m));
    }
    Ok(factors)
}

/// Divides out every prime below `limit`; returns those primes (with
/// repetition) and what is left
pub fn strip_small_primes(n: &BigUint, limit: u32) -> (Vec<BigUint>, BigUint) {
    let mut factors = Vec::new();
    let mut m = n.clone();
    if m.is_zero() {
        return (factors, m);
    }
    let mut d = 2u32;
    while d < limit && !m.is_one() {
        while (&m % d).is_zero() {
            factors.push(BigUint::from(d));
            m /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    (factors, m)
}

/// The smallest prime factor of n below `limit`, if there is one
pub fn smallest_prime_factor_below(n: &BigUint, limit: u32) -> Option<BigUint> {
    let mut d = 2u32;
    while d < limit {
        if BigUint::from(d) >= *n {
            return None;
        }
        if (n % d).is_zero() {
            return Some(BigUint::from(d));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Silent;

    fn f(n: u64) -> Vec<u64> {
        factorize(&BigUint::from(n), &Silent).unwrap().iter().map(|x| x.to_u64().unwrap()).collect()
    }

    #[test]
    fn small_numbers() {
        assert_eq!(f(1), Vec::<u64>::new());
        assert_eq!(f(2), vec![2]);
        assert_eq!(f(12), vec![2, 2, 3]);
        assert_eq!(f(97), vec![97]);
        assert_eq!(f(1_000_000_007 * 3 * 3), vec![3, 3, 1_000_000_007]);
        assert_eq!(f(u64::MAX), vec![3, 5, 17, 257, 641, 65537, 6700417]);
    }

    #[test]
    fn big_input() {
        // 2^70 * 1000003
        let n = (BigUint::one() << 70u32) * 1_000_003u32;
        let factors = factorize(&n, &Silent).unwrap();
        assert_eq!(factors.len(), 71);
        assert_eq!(factors[70], BigUint::from(1_000_003u32));
    }
}
