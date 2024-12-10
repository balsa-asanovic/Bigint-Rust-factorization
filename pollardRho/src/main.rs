use num_bigint::BigUint;
use num_traits::{One, Zero, ToPrimitive};
use num_integer::Integer;
use std::time::Instant;
use num_prime::nt_funcs::is_prime;

fn pollards_rho_brent(n: &BigUint) -> BigUint {
    let one = BigUint::one();
    let mut x = BigUint::from(2u32);
    let mut y = x.clone();
    let mut c = BigUint::from(1u32); // Constant in the polynomial
    let m: u64 = 100; // Tuning parameter for cycle size

    let gcd = |a: &BigUint, b: &BigUint| -> BigUint {
        a.gcd(b)
    };

    let mut factor = BigUint::zero();
    let mut r: u64 = 1;
    let mut q = BigUint::one();

    while &factor <= &one {
        x = y.clone();
        for _ in 0..r {
            y = (&y * &y + &c) % n;
        }

        let mut k: u64 = 0;
        while &k < &r && &factor <= &one {
            for _ in 0..std::cmp::min(m, r - k) {
                y = (&y * &y + &c) % n;
                let z = if &x > &y { &x - &y } else { &y - &x };
                q = (&q * &z) % n;
            }

            factor = gcd(&q, n);
            k += &m;
        }

        r *= 2;

        if &factor == n {
            // Retry with a new constant
            c += BigUint::one();
            x = BigUint::from(2u32);
            y = x.clone();
            r = 1;
            q = BigUint::one();
            factor = BigUint::zero();
        }
    }

    factor
}

fn pollards_rho(n: &BigUint) -> BigUint {
    let one = BigUint::one();
    let mut x = BigUint::from(2u32);
    let mut y = x.clone();
    let mut c = BigUint::from(1u32);

    let gcd = |a: &BigUint, b: &BigUint| -> BigUint {
        a.gcd(b)
    };

    loop {
        x = (&x * &x + &c) % n;
        y = (&y * &y + &c) % n;
        y = (&y * &y + &c) % n;

        let z = if &x > &y { &x - &y } else { &y - &x };
        let d = gcd(&z, n);

        if d > one && d < *n {
            return d; // Found a non-trivial factor
        } else if d == *n {
            // Retry with a new constant
            c += BigUint::one();
            x = BigUint::from(2u32);
            y = x.clone();
        }
    }
}

fn factorize(n: BigUint) -> Vec<BigUint> {
    let mut factors = Vec::new();
    let mut stack = vec![n];

    while let Some(num) = stack.pop() {
        if is_prime(&num, None).probably() {
            factors.push(num);
        } else {
            // let factor = pollards_rho(&num);
            let factor = pollards_rho_brent(&num);
            let quotient = &num / &factor;
            stack.push(factor);
            stack.push(quotient);
        }
    }

    factors
}

fn main() {
    use std::str::FromStr;

    // Test cases of varying difficulty
    let test_numbers = [
        "5506720404998399",
        "511827530582792689",
        "10000299997699931",
        "19058582368330305443953",
        "59514475383601324769",
        "7324664332612273527217365331687002987649",
        "59514475383601324769",
        "440934947019183408135471604249",
        "706986254800574513538506647978373214614790001209517",
        "180521637589890052384615985673488074706391529519176062656593797",
        "34547036557646276376699836873682170576193566814382047776003156187582146696227",
        "34546992610361036847835100427543306865267503156375127007033365951919384469822000147486603773",
        "34068289237159133887941521693429291388353396832632419761930148516508137258265648346011360902539554165939284681",
        "325623473415852922194895995986883442085541801085386132337237"
    ];

    for input in test_numbers.iter() {
        println!("\nFactoring: {}", input);
        let n = BigUint::from_str(input).expect("Invalid input number");
        let start = Instant::now();
        let factors = factorize(n.clone());
        let elapsed = start.elapsed();

        println!("Factors found: {:?}", factors);
        println!("Time taken: {:.2?}", elapsed);
    }
}
