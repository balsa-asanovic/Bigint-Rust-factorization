use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::str::FromStr;
use std::time::Instant;

fn trial_division_factorization(mut n: BigUint) -> Vec<BigUint> {
    let mut factors = Vec::new();
    let mut divisor = BigUint::from(2u32);

    while &divisor * &divisor <= n {
        if &n % &divisor == BigUint::zero() {
            factors.push(divisor.clone());
            n /= &divisor;
        } else {
            divisor += BigUint::one();
        }
    }

    if n > BigUint::one() {
        factors.push(n);
    }

    factors
}

fn main() {
    // Replace the string with your large number
    let number = BigUint::from_str("440934947019183408135471604249").unwrap();
    let start = Instant::now();
    let factors = trial_division_factorization(number.clone());
    let duration = start.elapsed();

    println!("Prime factors of {} are:", number);
    for factor in factors {
        println!("{}", factor);
    }
    println!("Factors found in {:?}", duration);
}
