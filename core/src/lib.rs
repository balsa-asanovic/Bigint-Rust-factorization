//! Integer factorization methods from a master's thesis on big number
//! factorization: trial division, Fermat's method, Pollard's rho (Floyd and
//! Brent) and a self-initialising quadratic sieve.
//!
//! [`factorize`] returns the complete prime factorization of n with the chosen
//! [`Method`]. Progress, log messages and cancellation go through an
//! [`Observer`], so front ends (a CLI, a GUI) can show a progress bar and stop
//! a run.
//!
//! ```
//! use factorization::{factorize, Method, Options, Silent};
//! use num_bigint::BigUint;
//!
//! let n: BigUint = "1000000016000000063".parse().unwrap();
//! let factors = factorize(&n, Method::Auto, &Options::default(), &Silent).unwrap();
//! assert_eq!(factors, vec![1000000007u64.into(), 1000000009u64.into()]);
//! ```

pub mod fermat;
pub mod qs;
pub mod rho;
pub mod trial;

use num_bigint::BigUint;
use num_prime::nt_funcs::is_prime;
use num_traits::{One, Zero};
use std::fmt;

pub use qs::{set_simd, QsOptions};

/// A factorization method.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Method {
    /// Small primes by trial division, then Pollard-Brent, then the quadratic
    /// sieve for whatever is left
    Auto,
    TrialDivision,
    Fermat,
    /// Pollard's rho with Floyd's cycle finding
    PollardRho,
    /// Pollard's rho with Brent's cycle finding, one walk per thread
    PollardBrent,
    QuadraticSieve,
}

impl Method {
    pub const ALL: [Method; 6] = [
        Method::Auto,
        Method::TrialDivision,
        Method::Fermat,
        Method::PollardRho,
        Method::PollardBrent,
        Method::QuadraticSieve,
    ];

    /// Human-readable name
    pub fn name(self) -> &'static str {
        match self {
            Method::Auto => "Auto",
            Method::TrialDivision => "Trial division",
            Method::Fermat => "Fermat's method",
            Method::PollardRho => "Pollard's rho (Floyd)",
            Method::PollardBrent => "Pollard's rho (Brent)",
            Method::QuadraticSieve => "Quadratic sieve",
        }
    }

    /// Short name used on the command line
    pub fn id(self) -> &'static str {
        match self {
            Method::Auto => "auto",
            Method::TrialDivision => "trial",
            Method::Fermat => "fermat",
            Method::PollardRho => "rho",
            Method::PollardBrent => "brent",
            Method::QuadraticSieve => "qs",
        }
    }

    /// One-line description of when the method is a good choice
    pub fn description(self) -> &'static str {
        match self {
            Method::Auto => "Picks methods by size: the fastest choice for any number",
            Method::TrialDivision => "Divides by every candidate up to the square root; only for small factors",
            Method::Fermat => "Fast when the two factors are close to each other",
            Method::PollardRho => "Finds small factors quickly, up to about 15 digits",
            Method::PollardBrent => "Faster variant of Pollard's rho, in parallel threads",
            Method::QuadraticSieve => "For hard numbers of about 20 to 90 digits",
        }
    }
}

impl std::str::FromStr for Method {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        Method::ALL
            .into_iter()
            .find(|m| m.id().eq_ignore_ascii_case(s))
            .ok_or_else(|| format!("unknown method '{}' (expected one of: {})", s, Method::ALL.map(|m| m.id()).join(", ")))
    }
}

/// Where a run is. `done` and `total` are in the stage's own units (divisors
/// tried, iterations, relations); `total` is `None` when the amount of work
/// cannot be known in advance (Fermat, Pollard's rho).
#[derive(Clone, Debug)]
pub struct Progress {
    pub stage: String,
    pub done: f64,
    pub total: Option<f64>,
}

impl Progress {
    /// Fraction of the stage done, if known
    pub fn fraction(&self) -> Option<f64> {
        self.total.filter(|&t| t > 0.0).map(|t| (self.done / t).clamp(0.0, 1.0))
    }
}

/// Receives progress and log messages, and can ask a run to stop. Methods
/// are called from worker threads, so implementations must be thread safe.
pub trait Observer: Sync {
    fn progress(&self, _progress: &Progress) {}
    fn log(&self, _message: &str) {}
    /// Polled regularly; return true to stop the run with [`Error::Cancelled`]
    fn cancelled(&self) -> bool {
        false
    }
}

/// An observer that ignores everything
pub struct Silent;
impl Observer for Silent {}

/// Settings shared by all methods.
#[derive(Clone, Debug)]
pub struct Options {
    /// Threads for the parallel methods (Pollard-Brent, quadratic sieve)
    pub threads: usize,
    pub qs: QsOptions,
}

impl Default for Options {
    fn default() -> Self {
        Options { threads: std::thread::available_parallelism().map_or(1, |t| t.get()), qs: QsOptions::default() }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    Cancelled,
    /// The method gave up without finding a factor
    Failed(String),
    InvalidInput(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Error::Cancelled => write!(f, "cancelled"),
            Error::Failed(why) => write!(f, "failed: {}", why),
            Error::InvalidInput(why) => write!(f, "invalid input: {}", why),
        }
    }
}

impl std::error::Error for Error {}

/// Probabilistic primality test (strong probable prime tests; for numbers
/// below 2^64 the answer is exact)
pub fn is_probable_prime(n: &BigUint) -> bool {
    is_prime(n, None).probably()
}

/// If n = r^k for some k >= 2, returns the smallest such root r > 1
pub fn perfect_power_root(n: &BigUint) -> Option<BigUint> {
    if *n < BigUint::from(4u32) {
        return None;
    }
    let mut best = None;
    for k in 2..=n.bits() as u32 {
        let r = n.nth_root(k);
        if r < BigUint::from(2u32) {
            break;
        }
        if r.pow(k) == *n {
            best = Some(r);
        }
    }
    best
}

/// Complete prime factorization of n, in ascending order with repeated
/// factors listed repeatedly. 1 has no prime factors; 0 is rejected.
pub fn factorize(n: &BigUint, method: Method, options: &Options, obs: &dyn Observer) -> Result<Vec<BigUint>, Error> {
    if n.is_zero() {
        return Err(Error::InvalidInput("0 has no prime factorization".into()));
    }
    if method == Method::TrialDivision {
        return trial::factorize(n, obs);
    }

    let mut factors = Vec::new();
    let mut n = n.clone();
    if method == Method::Auto {
        // Small primes are cheapest found directly
        obs.progress(&Progress { stage: "Trial division by small primes".into(), done: 0.0, total: None });
        let (small, rest) = trial::strip_small_primes(&n, AUTO_TRIAL_LIMIT);
        factors.extend(small);
        n = rest;
    }

    let mut stack = vec![n];
    while let Some(c) = stack.pop() {
        if obs.cancelled() {
            return Err(Error::Cancelled);
        }
        if c.is_one() {
            continue;
        }
        if is_probable_prime(&c) {
            factors.push(c);
            continue;
        }
        let d = split(&c, method, options, obs)?;
        debug_assert!(d > BigUint::one() && d < c && (&c % &d).is_zero(), "bad split of {}: {}", c, d);
        stack.push(&c / &d);
        stack.push(d);
    }
    factors.sort();
    Ok(factors)
}

/// Auto divides out primes below this before anything else
const AUTO_TRIAL_LIMIT: u32 = 10_000;

/// Below this many bits the quadratic sieve has too few primes to work with,
/// so it hands over to Pollard-Brent
const QS_MIN_BITS: u64 = 60;

/// Above this many bits Auto gives Pollard-Brent only a limited number of
/// iterations before switching to the quadratic sieve
const AUTO_RHO_BITS: u64 = 100;

/// Iterations per thread Auto lets Pollard-Brent try on large numbers; enough
/// for factors up to about 12 digits
const AUTO_RHO_BUDGET: u64 = 300_000;

/// A nontrivial divisor of the composite c
fn split(c: &BigUint, method: Method, options: &Options, obs: &dyn Observer) -> Result<BigUint, Error> {
    let failed = |what: &str| {
        if obs.cancelled() {
            Error::Cancelled
        } else {
            Error::Failed(format!("{} found no factor of {}", what, c))
        }
    };
    match method {
        Method::TrialDivision => unreachable!("trial division factors directly"),
        Method::Fermat => fermat::find_factor(c, obs).ok_or_else(|| failed("Fermat's method")),
        Method::PollardRho => rho::floyd(c, obs, None).ok_or_else(|| failed("Pollard's rho")),
        Method::PollardBrent => rho::brent_parallel(c, options.threads, obs, None).ok_or_else(|| failed("Pollard-Brent")),
        Method::QuadraticSieve => qs_split(c, options, obs),
        Method::Auto => {
            if let Some(r) = perfect_power_root(c) {
                return Ok(r);
            }
            if c.bits() <= AUTO_RHO_BITS {
                return rho::brent_parallel(c, options.threads, obs, None).ok_or_else(|| failed("Pollard-Brent"));
            }
            if let Some(d) = rho::brent_parallel(c, options.threads, obs, Some(AUTO_RHO_BUDGET)) {
                return Ok(d);
            }
            if obs.cancelled() {
                return Err(Error::Cancelled);
            }
            qs_split(c, options, obs)
        }
    }
}

/// Splits c with the quadratic sieve, after the cheap cases it cannot handle:
/// even numbers, perfect powers, tiny prime factors and small numbers
fn qs_split(c: &BigUint, options: &Options, obs: &dyn Observer) -> Result<BigUint, Error> {
    if let Some(p) = trial::smallest_prime_factor_below(c, 1000) {
        return Ok(p);
    }
    if let Some(r) = perfect_power_root(c) {
        return Ok(r);
    }
    if c.bits() < QS_MIN_BITS {
        obs.log(&format!("{} is too small for the quadratic sieve; using Pollard-Brent", c));
        return rho::brent_parallel(c, options.threads, obs, None)
            .ok_or_else(|| if obs.cancelled() { Error::Cancelled } else { Error::Failed(format!("no factor of {}", c)) });
    }
    // Polynomials are chosen at random, so a run that ends without a factor
    // (very rare) usually succeeds when repeated
    for attempt in 1..=3 {
        if let Some(d) = qs::find_factor(c, &options.qs, options.threads.max(1), obs) {
            return Ok(d);
        }
        if obs.cancelled() {
            return Err(Error::Cancelled);
        }
        obs.log(&format!("Quadratic sieve attempt {} found no factor; retrying", attempt));
    }
    Err(Error::Failed(format!("the quadratic sieve found no factor of {}", c)))
}
