use factorization::{factorize, Error, Method, Observer, Options, Silent};
use num_bigint::BigUint;
use std::sync::atomic::{AtomicBool, Ordering};

fn big(s: &str) -> BigUint {
    s.parse().unwrap()
}

fn run(n: &BigUint, method: Method) -> Vec<BigUint> {
    let factors = factorize(n, method, &Options::default(), &Silent).unwrap_or_else(|e| panic!("{:?} on {}: {}", method, n, e));
    let product: BigUint = factors.iter().product();
    assert_eq!(&product, n, "{:?}: factors {:?} don't multiply to {}", method, factors, n);
    assert!(factors.iter().all(factorization::is_probable_prime), "{:?}: non-prime factor in {:?}", method, factors);
    assert!(factors.windows(2).all(|w| w[0] <= w[1]), "{:?}: factors not sorted", method);
    factors
}

/// Methods that finish quickly on numbers up to ~20 digits
const ALL: [Method; 6] = Method::ALL;

#[test]
fn small_numbers_every_method() {
    for n in [1u64, 2, 3, 4, 6, 8, 9, 12, 15, 16, 25, 27, 49, 97, 100, 210, 1001, 65536, 999_983, 1_000_000] {
        for method in ALL {
            run(&BigUint::from(n), method);
        }
    }
}

#[test]
fn medium_numbers_every_method() {
    // Close factors, so Fermat and trial division are quick too
    for s in ["1000000016000000063", "10403", "8051", "999962000357"] {
        for method in ALL {
            run(&big(s), method);
        }
    }
}

#[test]
fn repeated_factors() {
    // p^2 * q: the old parallel Pollard-Brent dropped the repeated p
    let n = BigUint::from(1_000_003u64 * 1_000_003 * 999_983);
    for method in [Method::Auto, Method::PollardRho, Method::PollardBrent, Method::QuadraticSieve] {
        let f = run(&n, method);
        assert_eq!(f, vec![BigUint::from(999_983u32), BigUint::from(1_000_003u32), BigUint::from(1_000_003u32)]);
    }
}

#[test]
fn zero_is_rejected() {
    assert!(matches!(factorize(&BigUint::from(0u32), Method::Auto, &Options::default(), &Silent), Err(Error::InvalidInput(_))));
}

#[test]
fn prime_input() {
    let p = big("170141183460469231731687303715884105727"); // 2^127 - 1
    for method in ALL {
        assert_eq!(run(&p, method), vec![p.clone()]);
    }
}

#[test]
fn quadratic_sieve_semiprimes() {
    // Balanced semiprimes of 20-40 digits, plus a perfect square of a big prime
    for s in [
        "100000980001501",
        "1000000016000000063",
        "1376829625845551753637333535739511306397",
        "382676039434299398509748723415422439171406427",
    ] {
        let f = run(&big(s), Method::QuadraticSieve);
        assert_eq!(f.len(), 2, "{}", s);
    }
    let p = big("18743702525797846061");
    let f = run(&(&p * &p), Method::QuadraticSieve);
    assert_eq!(f, vec![p.clone(), p]);
}

#[test]
fn quadratic_sieve_near_its_size_limit() {
    // Balanced semiprimes of 18-26 digits, around where QS hands over to
    // Pollard-Brent (below 60 bits, about 18 digits)
    for s in [
        "429817972226084591",
        "8022079632502873181",
        "36652815755091954413",
        "703884094006465099327",
        "2208144254373077854637",
        "346411172391706337660743",
        "39526330883746150976488987",
    ] {
        assert_eq!(run(&big(s), Method::QuadraticSieve).len(), 2, "{}", s);
    }
}

#[test]
fn auto_on_mixed_numbers() {
    // 2^5 * 3 * a 20-digit prime * a 20-digit prime
    let n = big("96") * big("18743702525797846061") * big("73455584559697097777");
    let f = run(&n, Method::Auto);
    assert_eq!(f.len(), 8);
    // A 45-digit semiprime: needs the quadratic sieve
    let f = run(&big("382676039434299398509748723415422439171406427"), Method::Auto);
    assert_eq!(f.len(), 2);
}

#[test]
fn cancellation() {
    struct CancelAfterStart(AtomicBool);
    impl Observer for CancelAfterStart {
        fn progress(&self, _: &factorization::Progress) {
            self.0.store(true, Ordering::Relaxed);
        }
        fn cancelled(&self) -> bool {
            self.0.load(Ordering::Relaxed)
        }
    }
    // Hard enough that none of these could finish before the first progress report
    let n = big("1376829625845551753637333535739511306397");
    for method in [Method::TrialDivision, Method::Fermat, Method::PollardRho, Method::PollardBrent, Method::QuadraticSieve] {
        let obs = CancelAfterStart(AtomicBool::new(false));
        assert_eq!(factorize(&n, method, &Options::default(), &obs), Err(Error::Cancelled), "{:?}", method);
    }
}
