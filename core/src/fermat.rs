//! Fermat's method: write n = x^2 - y^2 = (x - y)(x + y).

use crate::{Observer, Progress};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};

/// How often (in values of x) to report progress and check for cancellation
const REPORT_EVERY: u64 = 1 << 14;

/// A nontrivial factor of the composite n, or `None` if cancelled.
///
/// Tries x = ceil(sqrt(n)), ceil(sqrt(n)) + 1, ... until x^2 - n is a square
/// y^2; then x - y divides n. That takes few steps when n has two factors
/// close to sqrt(n), and up to about n/2 steps otherwise.
///
/// Even n are handled first: n = 2 (mod 4) is never a difference of two
/// squares, so Fermat's loop alone would never end for them.
pub fn find_factor(n: &BigUint, obs: &dyn Observer) -> Option<BigUint> {
    if n.is_zero() || n.is_one() {
        return None;
    }
    if !n.bit(0) {
        return Some(BigUint::from(2u32));
    }

    let mut x = n.sqrt();
    if &x * &x < *n {
        x += 1u32;
    }
    // r = x^2 - n, updated as x grows: (x + 1)^2 - n = r + 2x + 1
    let mut r = &x * &x - n;
    // For odd composite n the search must succeed by x = (n + 9) / 6, since
    // its smallest factor is at least 3; past that n would have to be prime
    let x_max = (n + 9u32) / 6u32;

    let mut steps: u64 = 0;
    loop {
        if is_square(&r) {
            let y = r.sqrt();
            let d = &x - &y;
            if d > BigUint::one() {
                return Some(d);
            }
        }
        r += &x << 1;
        r += 1u32;
        x += 1u32;
        if x > x_max {
            return None;
        }

        steps += 1;
        if steps % REPORT_EVERY == 0 {
            if obs.cancelled() {
                return None;
            }
            obs.progress(&Progress { stage: "Fermat's method".into(), done: steps as f64, total: None });
        }
    }
}

/// Whether r is a perfect square. Most non-squares are rejected by their
/// residues mod 64, 63, 65 and 11 before the square root is computed.
fn is_square(r: &BigUint) -> bool {
    /// Bit t is set when t is a square mod m (m <= 128)
    const fn square_mask(m: u32) -> u128 {
        let mut mask = 0u128;
        let mut t = 0;
        while t < m {
            mask |= 1 << (t * t % m);
            t += 1;
        }
        mask
    }
    const MODULI: [(u32, u128); 4] = [(64, square_mask(64)), (63, square_mask(63)), (65, square_mask(65)), (11, square_mask(11))];
    for (m, mask) in MODULI {
        let residue = (r % m).to_u32().unwrap();
        if mask >> residue & 1 == 0 {
            return false;
        }
    }
    let s = r.sqrt();
    &s * &s == *r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Silent;

    fn f(n: u64) -> Option<u64> {
        find_factor(&BigUint::from(n), &Silent).map(|d| d.to_u64().unwrap())
    }

    #[test]
    fn finds_factors() {
        assert_eq!(f(15), Some(3));
        // Close factors: found in a handful of steps
        assert_eq!(f(1_000_003 * 1_000_033), Some(1_000_003));
        assert_eq!(f(1_000_000_007 * 1_000_000_009), Some(1_000_000_007));
        // Two consecutive 30-digit primes
        let p: BigUint = "100000000000000000000000000319".parse().unwrap();
        let q: BigUint = "100000000000000000000000000379".parse().unwrap();
        assert_eq!(find_factor(&(&p * &q), &Silent), Some(p));
        assert_eq!(f(25), Some(5));
        assert_eq!(f(3 * 1_000_003), Some(3));
    }

    #[test]
    fn even_numbers_terminate() {
        // n = 2 (mod 4) used to loop forever
        assert_eq!(f(6), Some(2));
        assert_eq!(f(2 * 1_000_003), Some(2));
    }

    #[test]
    fn prime_gives_none() {
        assert_eq!(f(1_000_003), None);
    }
}
