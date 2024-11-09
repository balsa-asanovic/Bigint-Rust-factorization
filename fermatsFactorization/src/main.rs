use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::str::FromStr;

fn integer_sqrt(n: &BigUint) -> BigUint {
    // Implement integer square root using the Newton-Raphson method or binary search
    if *n == BigUint::zero() || *n == BigUint::one() {
        return n.clone();
    }

    let two = BigUint::from(2u8);
    let mut x0 = n.clone();
    let mut x1 = (n / &two) + &two;

    while x1 < x0 {
        x0 = x1.clone();
        x1 = (&x1 + n / &x1) / &two;
    }

    x0
}

fn fermat_factorization(n: BigUint) -> BigUint {
    let mut x = integer_sqrt(&n);
    if &x * &x < n {
        x += BigUint::one();
    }
    let mut y2;

    loop {
        y2 = &x * &x - &n;

        // println!("x = {x} and y^2 = {y2}");

        if y2 < BigUint::zero() {
            x += BigUint::one();
            continue;
        }

        let y = integer_sqrt(&y2);

        if &y * &y == y2 {
            let factor1 = &x + &y;
            let factor2 = &x - &y;

            if factor2 != BigUint::one() && factor2 != BigUint::zero() {
                return factor1;
            } else {
                // Cannot factor further
                return BigUint::one();
            }
        }

        x += BigUint::one();
    }
}

fn main() {
    let n1 = BigUint::from_str("12345678901234567891").unwrap();
    let n2 = BigUint::from_str("12345678910987654321").unwrap();
    let n = &n1 * &n2;

    let factor1 = fermat_factorization(n.clone());
    let factor2 = &n / &factor1;

    println!("Factors are: {} and {}", factor1, factor2);
}
