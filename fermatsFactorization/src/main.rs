use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::str::FromStr;
use std::time::Instant;

fn fermat_factorization(n: BigUint) -> BigUint {
    let mut x = n.sqrt();
    if &x * &x < n {
        x += BigUint::one();
    }
    let mut y2;

    loop {
        y2 = &x * &x - &n;

        if y2 < BigUint::zero() {
            x += BigUint::one();
            continue;
        }

        let y = y2.sqrt();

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
    // let n1 = BigUint::from_str("100003").unwrap();
    // let n2 = BigUint::from_str("99999999977").unwrap();
    let n = BigUint::from_str("59514475383601324769").unwrap(); // &n1 * &n2;
    
    println!("Factoring number {}", n);

    let start = Instant::now();
    let factor1 = fermat_factorization(n.clone());
    let duration = start.elapsed();
    let factor2 = &n / &factor1;

    println!("Factors are: {} and {}", factor1, factor2);
    println!("Factors found in {:?}", duration);
}
