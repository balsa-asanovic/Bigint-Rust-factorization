//! Pollard's rho method, with Floyd's and with Brent's cycle finding.
//!
//! Both iterate f(y) = y^2 + c (mod n). Modulo an unknown prime factor p the
//! sequence starts repeating after about sqrt(p) steps, and then
//! gcd(x - y, n) reveals p.

use crate::{Observer, Progress};
use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, Zero};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

/// How many different constants c to try before giving up
const MAX_CONSTANTS: u64 = 64;

/// How often (in iterations) to report progress and check for cancellation
const REPORT_EVERY: u64 = 1 << 12;

fn f(y: &BigUint, c: &BigUint, n: &BigUint) -> BigUint {
    (y * y + c) % n
}

fn abs_diff(a: &BigUint, b: &BigUint) -> BigUint {
    if a > b { a - b } else { b - a }
}

/// A nontrivial factor of the composite n using Floyd's cycle finding: x
/// takes one step, y two, and every step tests gcd(x - y, n). When the gcd is
/// n itself the walk failed and a new constant c is tried.
///
/// Returns `None` if cancelled, if `max_iterations` (in total) runs out, or
/// if every constant fails.
pub fn floyd(n: &BigUint, obs: &dyn Observer, max_iterations: Option<u64>) -> Option<BigUint> {
    if n <= &BigUint::one() {
        return None;
    }
    if !n.bit(0) {
        return Some(BigUint::from(2u32));
    }
    let mut iterations: u64 = 0;
    for c in 1..=MAX_CONSTANTS {
        let c = BigUint::from(c);
        let mut x = BigUint::from(2u32);
        let mut y = x.clone();
        loop {
            x = f(&x, &c, n);
            y = f(&f(&y, &c, n), &c, n);
            let d = abs_diff(&x, &y).gcd(n);
            if d == *n {
                break; // this walk failed: next constant
            }
            if !d.is_one() {
                return Some(d);
            }
            iterations += 1;
            if iterations % REPORT_EVERY == 0 {
                if obs.cancelled() || max_iterations.is_some_and(|m| iterations >= m) {
                    return None;
                }
                obs.progress(&Progress { stage: "Pollard's rho (Floyd)".into(), done: iterations as f64, total: None });
            }
        }
    }
    None
}

/// Result of one Brent walk
enum Walk {
    Found(BigUint),
    /// gcd came out as n even after backtracking: try another constant
    Failed,
    /// Cancelled, stopped by another thread, or out of iterations
    Stopped,
}

/// One Brent walk with constant c from y = x0.
///
/// y moves ahead in stretches of length r = 1, 2, 4, ... while x stays at the
/// start of each stretch. The differences |x - y| are multiplied together
/// mod n and a gcd is taken only every `m` steps, which is much cheaper than
/// a gcd per step. If that gcd is n (several factors caught in one batch),
/// the batch is replayed one step at a time from its saved start `ys`, as in
/// Brent's paper, instead of discarding the walk.
fn brent_walk(n: &BigUint, c: &BigUint, x0: &BigUint, stop: &mut dyn FnMut(u64) -> bool) -> Walk {
    const M: u64 = 128;
    let mut y = x0.clone();
    let mut x = y.clone();
    let mut ys = y.clone();
    let mut q = BigUint::one();
    let mut g = BigUint::one();
    let mut r: u64 = 1;
    let mut steps: u64 = 0;

    while g.is_one() {
        x = y.clone();
        for _ in 0..r {
            y = f(&y, c, n);
        }
        let mut k = 0;
        while k < r && g.is_one() {
            ys = y.clone();
            let batch = M.min(r - k);
            for _ in 0..batch {
                y = f(&y, c, n);
                q = (q * abs_diff(&x, &y)) % n;
            }
            g = q.gcd(n);
            k += batch;
            steps += batch;
            if stop(steps) {
                return Walk::Stopped;
            }
        }
        r *= 2;
    }

    if g == *n {
        // Backtrack: redo the last batch one step at a time
        loop {
            ys = f(&ys, c, n);
            g = abs_diff(&x, &ys).gcd(n);
            if !g.is_one() {
                break;
            }
        }
    }
    if g == *n {
        Walk::Failed
    } else {
        Walk::Found(g)
    }
}

/// A nontrivial factor of the composite n with Brent's variant, running
/// `threads` independent walks (different constants c) in parallel; the
/// first factor found wins.
///
/// Returns `None` if cancelled, if `max_iterations` (per thread) runs out, or
/// if every constant fails.
pub fn brent_parallel(n: &BigUint, threads: usize, obs: &dyn Observer, max_iterations: Option<u64>) -> Option<BigUint> {
    if n <= &BigUint::one() {
        return None;
    }
    if !n.bit(0) {
        return Some(BigUint::from(2u32));
    }
    let threads = threads.max(1) as u64;
    let found = AtomicBool::new(false);
    let total_steps = AtomicU64::new(0);

    let result = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                let (found, total_steps) = (&found, &total_steps);
                scope.spawn(move || {
                    let mut reported = 0;
                    let mut used = 0;
                    // Thread t tries constants t + 1, t + 1 + threads, ...
                    let mut c = t + 1;
                    while c <= MAX_CONSTANTS * threads {
                        let x0 = BigUint::from(2 + t);
                        let mut stop = |steps: u64| {
                            // Steps arrive in batches, so report whenever the
                            // shared count crosses a multiple of REPORT_EVERY
                            let before = total_steps.fetch_add(steps - reported, Ordering::Relaxed);
                            let all = before + steps - reported;
                            reported = steps;
                            if before / REPORT_EVERY != all / REPORT_EVERY {
                                obs.progress(&Progress { stage: "Pollard's rho (Brent)".into(), done: all as f64, total: None });
                            }
                            found.load(Ordering::Relaxed)
                                || obs.cancelled()
                                || max_iterations.is_some_and(|m| used + steps >= m)
                        };
                        match brent_walk(n, &BigUint::from(c), &x0, &mut stop) {
                            Walk::Found(d) => {
                                found.store(true, Ordering::Relaxed);
                                return Some(d);
                            }
                            Walk::Stopped => return None,
                            Walk::Failed => {
                                used += reported;
                                reported = 0;
                                c += threads;
                            }
                        }
                    }
                    None
                })
            })
            .collect();
        handles.into_iter().filter_map(|h| h.join().expect("Pollard-Brent thread panicked")).next()
    });
    debug_assert!(result.as_ref().map_or(true, |d| !d.is_zero() && (n % d).is_zero()));
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Silent;
    use num_traits::ToPrimitive;

    fn check(n: u64, d: Option<BigUint>) {
        let d = d.expect("no factor").to_u64().unwrap();
        assert!(d > 1 && d < n && n % d == 0, "{} is not a factor of {}", d, n);
    }

    #[test]
    fn floyd_finds_factors() {
        for n in [15u64, 8051, 10403, 1_000_000_016_000_000_063, 4, 9, 25] {
            check(n, floyd(&BigUint::from(n), &Silent, None));
        }
    }

    #[test]
    fn brent_finds_factors() {
        for n in [15u64, 8051, 10403, 1_000_000_016_000_000_063, 4, 9, 25, 49, 1_000_003 * 1_000_003] {
            for threads in [1, 3] {
                check(n, brent_parallel(&BigUint::from(n), threads, &Silent, None));
            }
        }
    }

    #[test]
    fn budget_stops() {
        // Product of two 20-digit primes: far beyond 10k iterations
        let n: BigUint = "1376829625845551753637333535739511306397".parse().unwrap();
        assert!(brent_parallel(&n, 2, &Silent, Some(10_000)).is_none());
    }
}
