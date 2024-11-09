use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::str::FromStr;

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
    let number = BigUint::from_str("999999999999999999999999999999999841").unwrap();
    let factors = trial_division_factorization(number.clone());

    println!("Prime factors of {} are:", number);
    for factor in factors {
        println!("{}", factor);
    }
}
