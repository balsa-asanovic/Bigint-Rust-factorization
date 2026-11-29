//! Self-initialising quadratic sieve (SIQS).
//!
//! [`find_factor`] splits an odd composite n that is not a prime power into
//! two factors. The parts are:
//! - `params`: parameter table, Knuth-Schroeppel multiplier, factor base
//! - `sieve`: polynomials, the sieve itself and trial division of candidates
//! - `linalg`: structured Gaussian elimination (Pomerance-Smith), dense
//!   elimination over GF(2) and the square root step
//! - `arith`: small number theory helpers

mod arith;
mod linalg;
mod params;
mod sieve;

use arith::*;
use linalg::*;
use params::*;
use sieve::*;

use crate::{Observer, Progress};
use num_bigint::{BigInt, BigUint, ToBigInt};
use num_integer::Integer;
use num_prime::nt_funcs::is_prime;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::Rng;
use std::collections::{BTreeSet, HashSet};
use std::time::Instant;

pub use sieve::set_simd;

/// Tuning overrides for the quadratic sieve; `None` means "choose by size of n".
#[derive(Clone, Debug, Default)]
pub struct QsOptions {
    /// Number of factor base primes
    pub factor_base_size: Option<usize>,
    /// Sieve half-width M: each polynomial is sieved over [-M, M]
    pub sieve_range: Option<i64>,
    /// Large primes up to this multiple of the largest factor base prime are
    /// kept in partial relations; 1 turns the large prime variation off
    pub lp_multiplier: Option<u64>,
    /// Knuth-Schroeppel multiplier; 1 means none
    pub multiplier: Option<u64>,
    /// How many bits below log2(M sqrt(n)) a sieve value may be and still be checked
    pub slack: Option<u64>,
    /// Skip structured Gaussian elimination before the dense elimination
    pub no_reduce: bool,
}

/// Finds a nontrivial factor of n with the quadratic sieve.
///
/// n should be an odd composite that is not a perfect power and has no
/// small prime factors (the caller strips those). Returns `None` if the run
/// ends without a factor (no dependency gave one, or it was cancelled; check
/// `obs.cancelled()` to tell them apart).
pub fn find_factor(n: &BigUint, options: &QsOptions, threads: usize, obs: &dyn Observer) -> Option<BigUint> {
    let original_n = n.to_bigint().unwrap();

    // Sieve kn for a small multiplier k; relations u^2 = v (mod kn) also hold
    // mod n, and the square root step below works mod n
    let multiplier = options.multiplier.unwrap_or_else(|| choose_multiplier(&original_n));
    let n = &original_n * multiplier;
    let (factor_base_size, sieve_range, lp_multiplier) = siqs_choose_parameters(&n);
    let factor_base_size = options.factor_base_size.unwrap_or(factor_base_size);
    let sieve_range = options.sieve_range.unwrap_or(sieve_range);
    let lp_multiplier = options.lp_multiplier.unwrap_or(lp_multiplier);
    obs.log(&format!(
        "Multiplier {}; Factor base size {}; Sieve range {}; Large prime multiplier {}; Threads {}",
        multiplier, factor_base_size, sieve_range, lp_multiplier, threads
    ));

    let factor_base = generate_factor_base(&n, factor_base_size);

    let start_sieve = Instant::now();
    let (smooth_numbers, csr_matrix) = siqs_sieve(&n, &factor_base, sieve_range, lp_multiplier, threads, options.slack, obs);
    obs.log(&format!("Sieving took {:?}", start_sieve.elapsed()));
    if obs.cancelled() {
        return None;
    }
    if smooth_numbers.len() < factor_base.len() - 2 {
        obs.log(&format!("Couldn't find enough smooth numbers, found only {}", smooth_numbers.len()));
        return None;
    }
    obs.log(&format!("Generated {} smooth numbers", smooth_numbers.len()));

    obs.progress(&Progress { stage: "Quadratic sieve: linear algebra".into(), done: 0.0, total: None });

    // One column per factor base prime plus one for the sign (-1)
    let num_cols = factor_base.len() + 1;
    let start_gauss = Instant::now();
    let reduced = if options.no_reduce {
        None
    } else {
        let start = Instant::now();
        let reduced = structured_gaussian_elimination(&csr_matrix, num_cols, 64);
        obs.log(&format!(
            "Structured elimination: {} x {} matrix reduced to {} x {} with {} row additions in {:?}",
            csr_matrix.len(), num_cols, reduced.rows.len(), reduced.num_cols, reduced.additions.len(), start.elapsed()
        ));
        Some(reduced)
    };

    let start = Instant::now();
    let dependencies = match &reduced {
        Some(reduced) => gf2_dependencies(&reduced.rows, reduced.num_cols),
        None => {
            let rows: Vec<Vec<usize>> = csr_matrix.iter().map(|r| r.iter().copied().collect()).collect();
            gf2_dependencies(&rows, num_cols)
        }
    };
    obs.log(&format!("Dense elimination took {:?}", start.elapsed()));

    obs.progress(&Progress { stage: "Quadratic sieve: square roots".into(), done: 0.0, total: Some(dependencies.len() as f64) });
    let mut result = None;
    for (tried, dependency) in dependencies.iter().enumerate() {
        if obs.cancelled() {
            return None;
        }
        // Map a dependency of the reduced matrix back to the original relations
        let expanded;
        let dependency = match &reduced {
            Some(reduced) => {
                expanded = reduced.expand(dependency);
                &expanded
            }
            None => dependency,
        };
        if dependency.is_empty() {
            continue;
        }
        if let Some((factor, _)) = find_factors_from_dependencies(&smooth_numbers, &factor_base, dependency, &original_n) {
            obs.log(&format!("Found a factor after trying {} of {} dependencies", tried + 1, dependencies.len()));
            result = factor.to_biguint();
            break;
        }
        obs.progress(&Progress {
            stage: "Quadratic sieve: square roots".into(),
            done: (tried + 1) as f64,
            total: Some(dependencies.len() as f64),
        });
    }
    if result.is_none() {
        obs.log(&format!("Tried all {} dependencies without a factor", dependencies.len()));
    }
    obs.log(&format!("Gaussian took {:?}", start_gauss.elapsed()));
    result
}
