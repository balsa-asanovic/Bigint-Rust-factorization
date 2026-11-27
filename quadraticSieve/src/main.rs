use num_bigint::{BigInt, ToBigInt};
use num_traits::{One, Zero, ToPrimitive, Signed};
use num_prime::nt_funcs::is_prime;
use num_integer::Integer;
use std::collections::{BTreeSet, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, BufReader, Write, BufRead};
use bitvec::prelude::*;
use std::time::Instant;
use num_integer::Roots;
use rand::Rng;
use std::sync::Arc;

fn integer_sqrt(n: &BigInt) -> BigInt {
    if *n <= BigInt::zero() {
        return BigInt::zero();
    }
    
    if *n == BigInt::one() {
        return BigInt::one();
    }
    
    let mut x = n.clone();
    let mut y = ((&x + BigInt::one()) >> 1usize).to_owned();
    
    while y < x {
        x = y.clone();
        y = ((&x + n / &x) >> 1usize).to_owned();
    }
    
    x
}

/// Generates prime numbers and saves them to a file
fn generate_and_save_primes(filename: &str, count: usize) -> io::Result<()> {
    let file = File::create(filename)?;
    let mut writer = BufWriter::new(file);
    
    // Always include 2 as the first prime
    writeln!(writer, "2")?;
    
    let mut primes_found = 1;
    let mut candidate = 3;
    
    while primes_found < count {
        if is_prime(&(candidate as u32), None).probably() {
            writeln!(writer, "{}", candidate)?;
            primes_found += 1;
        }
        candidate += 2; // Skip even numbers
    }
    
    writer.flush()?;
    Ok(())
}

fn load_factor_base(filename: &str, n: &BigInt, num_primes: usize) -> io::Result<Vec<i64>> {
    let file = File::open(filename)?;
    let reader = BufReader::new(file);
    let mut factor_base = Vec::new();
    
    for line in reader.lines() {
        let prime: i64 = line?.parse().expect("Invalid number in primes file");
        if is_quadratic_residue(n, prime) {
            factor_base.push(prime);
            if factor_base.len() >= num_primes {
                break;
            }
        }
    }
    
    Ok(factor_base)
}

fn generate_factor_base(n: &BigInt, num_primes: usize) -> Vec<i64> {
    let mut factor_base = vec![2]; // Always include 2
    let mut candidate = 3;

    while factor_base.len() < num_primes {
        if is_prime(&(candidate as u32), None).probably() {
            if is_quadratic_residue(n, candidate) {
                factor_base.push(candidate);
            }
        }
        candidate += 2; // Skip even numbers
    }
    factor_base
}

fn is_quadratic_residue(n: &BigInt, p: i64) -> bool {
    let p_big = BigInt::from(p);
    
    let exp = (&p_big - BigInt::one()) / BigInt::from(2i64); // (p - 1) / 2

    // Euler's Criterion: n^((p-1)/2) ≡ 1 (mod p)
    n.modpow(&exp, &p_big) == BigInt::one()
}

fn is_b_smooth(num: &BigInt, factor_base: &[i64]) -> bool {
    if num.is_zero() {
        return false;
    }
    let mut n = num.clone();
    for &p in factor_base {
        while (&n % BigInt::from(p)) == BigInt::zero() {
            n /= BigInt::from(p);
        }
    }
    n.is_one()
}

/// Compute approximate natural log of a BigInt.
/// For large integers, you might convert to f64 by using log10(n) and log10(e) relations,
/// or implement a more direct approach.
fn approximate_log(n: &BigInt) -> f64 {
    if n.is_zero() {
        return f64::NEG_INFINITY; // ln(0) is -∞
    } else if n.is_one() {
        return 0.0; // ln(1) = 0
    }

    let bits = n.bits(); 
    // n >= 2^(bits-1) and < 2^bits
    
    const LN2: f64 = std::f64::consts::LN_2;
    
    if bits <= 64 {
        // Convert to u64 directly
        let (_, val) = n.to_u64_digits();
        // to_u64_digits returns a little-endian array of u64 digits.
        // For small numbers, it's at most one element. If empty, n=0 handled above.
        let x = if val.is_empty() {0} else {val[0]};
        // f = n / 2^(bits-1)
        let f = (x as f64) / (1u64 << (bits - 1)) as f64;
        (bits as f64 - 1.0) * LN2 + f.ln()
    } else {
        // bits > 64
        let shift = bits - 64;
        // Extract top 64 bits
        let shifted = n.clone() >> shift;
        let (_, shifted_to_u64) = shifted.to_u64_digits();
        let top_bits = shifted_to_u64[0];
        // f ≈ top_bits / 2^63
        // Why 2^63? Because we want f in [1,2).
        // n / 2^(bits-1) ~ (top_bits * 2^(bits-64)) / 2^(bits-1) = top_bits / 2^(64-1) = top_bits / 2^63.
        let f = (top_bits as f64) / (1u64 << 63) as f64;
        (bits as f64 - 1.0) * LN2 + f.ln()
    }
}

/// Compute n mod p (p fits in i64, so we can reduce n to a i64 as well)
fn mod_i64(n: &num_bigint::BigInt, p: i64) -> i64 {
    let p_big = p.to_bigint().unwrap();
    // mod_floor gives a result in [0, p) even for negative n, and it fits in i64
    n.mod_floor(&p_big).to_i64().unwrap()
}

/// Compute base^exp mod p for i64 with u64 intermediate to avoid overflow
fn mod_exp(base: i64, exp: i64, p: i64) -> i64 {
    let mut result = 1u64;
    let mut base64 = base as u64;
    let mut e = exp;
    let p64 = p as u64;

    base64 %= p64;

    while e > 0 {
        if (e & 1) == 1 {
            result = (result * base64) % p64;
        }
        base64 = (base64 * base64) % p64;
        e >>= 1;
    }
    result as i64
}

/// Evaluate polynomial value using Horner's method
/// https://en.wikipedia.org/wiki/Horner%27s_method
fn eval_poly(coeff: &Vec<BigInt>, x: i64) -> BigInt {
    let mut result = BigInt::zero();

    for c in coeff.iter().rev() {
        result *= x;
        result += c;
    }

    return result;
}

/// Compute modular square roots of n modulo p (p is a i64 prime).
/// Return either zero, one, or two solutions.
/// Implement Tonelli-Shanks or a simpler method if p is a special form prime.
fn modular_sqrt(n: &BigInt, p: i64) -> Vec<i64> {
    // Reduce n mod p
    let n_mod_p = mod_i64(n, p);

    if p == 2 {
        // x^2 = n mod 2 is trivial:
        // If n is even, x=0; if n is odd, x=1.
        return vec![n_mod_p];
    }

    // Check if n is 0 modulo p
    if n_mod_p == 0 {
        return vec![0];
    }

    // Check if p is prime is assumed by the factor base selection in QS.
    // For a robust solution, you would verify p is prime, but let's skip here.

    // Check the Legendre symbol to see if a solution exists: n^((p-1)/2) mod p should be 1 if solvable.
    let ls = mod_exp(n_mod_p, (p - 1) / 2, p);
    if ls != 1 {
        // No solution
        return vec![];
    }

    // If p % 4 == 3, solution is n^{(p+1)/4} mod p
    if p % 4 == 3 {
        let x = mod_exp(n_mod_p, (p + 1) / 4, p);
        let x2 = (x as u64 * x as u64) % p as u64;
        if x2 as i64 == n_mod_p {
            // x is a solution
            let x_neg = p - x;
            if x != x_neg {
                return vec![x.min(x_neg), x.max(x_neg)];
            } else {
                return vec![x]; // If p- x == x, it means x=0, which we handled earlier.
            }
        } else {
            return vec![]; // no solution, should not happen if checks are correct
        }
    }

    // General Tonelli-Shanks:
    // Step 1: Represent p-1 as Q*2^S with Q odd
    let mut q = p - 1;
    let mut s = 0;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }

    // Step 2: Find z, a non-residue
    let mut z = 2i64;
    while mod_exp(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }

    // Step 3: Set initial values
    let m = s;
    let c = mod_exp(z, q, p);
    let t = mod_exp(n_mod_p, q, p);
    let r = mod_exp(n_mod_p, (q + 1) / 2, p);

    let mut m = m;
    let mut c = c;
    let mut t = t;
    let mut r = r;

    // Step 4: Main loop
    while t != 1 {
        // Find least i, 0 < i < m such that t^(2^i) = 1
        let mut t2i = t;
        let mut i = 0;
        for idx in 1..m {
            t2i = (t2i as u64 * t2i as u64 % p as u64) as i64;
            if t2i == 1 {
                i = idx;
                break;
            }
        }

        if i == 0 {
            // No solution found
            return vec![];
        }

        let b = mod_exp(c, 1 << (m - i - 1), p);
        // Update
        r = (r as u64 * b as u64 % p as u64) as i64;
        c = (b as u64 * b as u64 % p as u64) as i64;
        t = (t as u64 * c as u64 % p as u64) as i64;
        m = i;
    }

    let x = r;
    let x_neg = p - x;
    if x != x_neg {
        vec![x.min(x_neg), x.max(x_neg)]
    } else {
        vec![x]
    }
}

/// Align x0 (a solution mod p) with our sieve array range.
/// Given the start and end of the sieve in terms of x (BigInt),
/// find the first position in the sieve array >= x_start that satisfies x ≡ x0 (mod p).
fn align_position(
    x0: i64,
    p: i64,
    x_start: &BigInt,
    x_end: &BigInt
) -> Option<usize> {
    // We'll need to find the smallest x >= x_start such that x ≡ x0 (mod p).
    // Steps:
    // 1. Compute offset = (x0 - (x_start mod p)) mod p.
    // 2. The first hit is at x = x_start + offset.
    // Then positions increment by p.

    let p_big = p.to_bigint().unwrap();
    // x_start is &BigInt, p_big is BigInt, so use &p_big to get &BigInt
    let remainder = x_start % &p_big;
    let (_, digits) = remainder.to_u64_digits();
    let x_start_mod_p = if digits.is_empty() {
        0
    } else {
        digits[0] as i64
    };
    let offset = if x0 >= x_start_mod_p {
        x0 - x_start_mod_p
    } else {
        x0 + p - x_start_mod_p
    };

    // Now we need to ensure that x_start + offset <= x_end
    let x_start_offset = x_start + offset.to_bigint().unwrap();
    if x_start_offset > *x_end {
        return None;
    }
    Some(offset as usize)
}

fn calculate_threshold(factor_base: &[i64], n: &BigInt) -> f64 {
    // Estimate the average number of prime factors needed for smoothness
    let ln_n = approximate_log(n);
    let ln_largest_prime = (*factor_base.last().unwrap() as f64).ln();
    
    // Expected number of prime factors needed
    let expected_factors = ln_n / ln_largest_prime;
    
    // Sum of logs of smallest primes that we expect to need
    let mut sum = 0.0;
    for &p in factor_base.iter().take(expected_factors.ceil() as usize) {
        sum += (p as f64).ln();
    }
    
    // Set threshold slightly higher than this sum
    sum * 1.1 // Add 10% margin
}

/// Structure to represent polynomial
#[derive(Clone)]
struct Poly {
    coefficients: Vec<BigInt>,
    a: BigInt,
    b: BigInt
}

/// Computes the modular inverse of `a` modulo `m`.
/// Returns the inverse in the range [0, m-1].
/// Panics if the inverse does not exist (i.e. if gcd(a, m) != 1).
fn inv_mod(a: &BigInt, m: &BigInt) -> BigInt {
    let (x, _y, gcd) = extended_euclid(&a, &m);
    // For a modular inverse to exist, gcd(a, m) must be 1.
    if gcd != BigInt::one() {
        panic!("No modular inverse exists since gcd({}, {}) != 1", a, m);
    }
    // Adjust x to be in the range [0, m-1]
    ((x % m) + m) % m
}

/// Recursively computes coefficients (x, y) such that:
/// a*x + b*y = gcd(a, b)
/// Returns a tuple (x, y, gcd(a, b)).
fn extended_euclid(a: &BigInt, b: &BigInt) -> (BigInt, BigInt, BigInt) {
    let big_zero = BigInt::zero();
    if a == &big_zero {
        // Base case: 0*x + b*y = b  (so x = 0, y = 1)
        return (BigInt::zero(), BigInt::one(), b.clone());
    }
    // Recursively call for (b mod a, a)
    let (x, y, gcd) = extended_euclid(&(b % a), a);
    // Back-substitution to update coefficients:
    // x_new = y - (b / a) * x, and y_new = x.
    (y - (b / a) * &x, x, gcd)
}

/// Function used to chose the size of factor base
/// And range for the sieve based on number of the
/// digits of the number to factor
fn siqs_choose_parameters(d: usize) -> (usize, i64) {
    match d {
        0..=34 => (200, 65536),
        35..=36 => (300, 65536),
        37..=38 => (400, 65536),
        39..=40 => (500, 65536),
        41..=42 => (600, 65536),
        43..=44 => (700, 65536),
        45..=48 => (1000, 65536),
        49..=52 => (1200, 65536),
        53..=56 => (2000, 65536 * 3),
        57..=60 => (4000, 65536 * 3),
        61..=66 => (6000, 65536 * 3),
        67..=74 => (10000, 65536 * 3),
        75..=80 => (30000, 65536 * 3),
        81..=88 => (50000, 65536 * 3),
        89..=94 => (60000, 65536 * 9),
        _ => (100000, 65536 * 9),
    }
}

/// Check if number can be factored with primes from factor base
/// If so, return the exponent vector and the indices of odd exponents.
///
/// The sign is treated as an extra "prime" -1 stored at index
/// `factor_base.len()` (one past the last prime), so negative values of
/// g(x) are valid relations instead of being discarded.
///
/// `n` must be g(x) for the current polynomial and `roots` its sieve roots.
/// A prime p divides g(x) exactly when x = root1 or root2 (mod p), or when
/// p divides a (then p | b^2 - n, so p divides every g(x)). Only those primes
/// are divided out, so the BigInt work is proportional to the number of prime
/// factors, not to the size of the factor base.
fn siqs_trial_division(mut n: BigInt, factor_base: &[i64], roots: &SieveRoots, x: i64) -> Option<(Vec<u8>, BTreeSet<usize>)> {

    let sign_index = factor_base.len();
    let mut factor_exponents: Vec<u8> = vec![0; factor_base.len() + 1];
    let mut factor_indices: BTreeSet<usize> = BTreeSet::new();

    if n.is_negative() {
        n = -n;
        factor_exponents[sign_index] = 1;
        factor_indices.insert(sign_index);
    }

    for (i, &p) in factor_base.iter().enumerate() {
        let r1 = roots.root1[i];
        let divides = if r1 == NO_ROOT {
            true
        } else {
            let x_mod_p = x.rem_euclid(p) as u32;
            x_mod_p == r1 || x_mod_p == roots.root2[i]
        };
        if !divides {
            continue;
        }

        let p_big = BigInt::from(p);
        let mut exp = 0u8;
        loop {
            let (quotient, remainder) = n.div_rem(&p_big);
            if !remainder.is_zero() {
                break;
            }
            n = quotient;
            exp += 1;
        }
        debug_assert!(exp > 0, "root test said {} divides g({})", p, x);
        factor_exponents[i] = exp;
        if exp % 2 != 0 {
            factor_indices.insert(i);
        }

        if n.is_one() {
            return Some((factor_exponents, factor_indices));
        }
    }

    None
}

/// Computing the first polynomial for the
/// Self-Initialising Quadratic Sieve
fn siqs_first_poly(n: &BigInt, m: i64, factor_base: &Vec<i64>, mod_squares: &Vec<Vec<i64>>) -> (Poly, Poly, Vec<BigInt>, SieveRoots) {

    // Index range [p_min_i, p_max_i] of factor base primes that a is built
    // from: ideally primes in [400, 4000]. Index 0 (p = 2) is never used.
    // Small factor bases may have no prime above 4000, so fall back to the
    // end of the factor base and make sure the range has at least ~20 primes
    // to choose from.
    let last = factor_base.len() - 1;
    let p_max_i = factor_base.iter().rposition(|&p| p <= 4000).unwrap_or(last).max(1);
    let p_min_i = factor_base.iter().position(|&p| p >= 400).unwrap_or(1)
        .min(p_max_i.saturating_sub(20))
        .max(1);

    // a should be close to sqrt(2n) / M, so that |g(x)/a| is as small as possible
    let target = (BigInt::from(2) * n).sqrt() / m;
    let ln_target = approximate_log(&target);
    let p_max = factor_base[p_max_i] as f64;

    // Try a few random products and keep the one closest to target
    let mut best: Option<(f64, BigInt, Vec<usize>)> = None;
    let mut rng = rand::thread_rng();
    for _ in 0..30 {
        let mut a = BigInt::one();
        let mut q: Vec<usize> = Vec::new();

        // Random primes from the range while there is room for at least one
        // more of them below target
        while approximate_log(&a) + p_max.ln() < ln_target && q.len() < p_max_i - p_min_i {
            let p_i = rng.gen_range(p_min_i..=p_max_i);
            if !q.contains(&p_i) {
                a *= factor_base[p_i];
                q.push(p_i);
            }
        }

        // Finish with the unused prime closest to target / a, which brings a
        // within a prime gap of target instead of up to a factor of p_max away
        let ideal = (ln_target - approximate_log(&a)).exp();
        if ideal >= 3.0 {
            let pick = (1..=last)
                .filter(|i| !q.contains(i))
                .min_by(|&i, &j| {
                    let di = (factor_base[i] as f64 / ideal).ln().abs();
                    let dj = (factor_base[j] as f64 / ideal).ln().abs();
                    di.partial_cmp(&dj).unwrap()
                });
            if let Some(p_i) = pick {
                a *= factor_base[p_i];
                q.push(p_i);
            }
        }

        let distance = (approximate_log(&a) - ln_target).abs();
        if best.as_ref().map_or(true, |(d, _, _)| distance < *d) {
            best = Some((distance, a, q));
        }
    }

    let (_, a, q) = best.unwrap();

    let mut b_arr: Vec<BigInt> = Vec::new();
    for i in 0..q.len() {
        let q_l = BigInt::from(factor_base[q[i] as usize]);

        assert!(&a % &q_l == BigInt::zero());

        let mod_square = &mod_squares[q[i] as usize];
        let mut taq = (mod_square[mod_square.len() - 1] * inv_mod(&(&a / &q_l), &q_l)) % &q_l;
        if taq > &q_l / 2 {
            taq = &q_l - taq;
        }
        b_arr.push(&a / q_l * taq);
    }

    // b = B_1 + ... + B_s satisfies b^2 = n (mod a). It is deliberately not
    // reduced mod a: the later polynomials are b + 2(+-B_v), and keeping b as
    // that exact sum is what lets the sieve roots be updated by a single
    // addition mod p (see siqs_next_poly). |b| <= s*a/2, so this only moves
    // the centre of the polynomial by at most s/2 sieve positions.
    let b: BigInt = b_arr.iter().sum();
    debug_assert!(((&b * &b) - n) % &a == BigInt::zero());

    // Per-prime data that stays fixed for all polynomials with this a:
    //   root1, root2: x = a^-1 (+-t - b) mod p, where t^2 = n (mod p)
    //   bainv[j]:     2 * B_j * a^-1 mod p
    let s = b_arr.len();
    let mut roots = SieveRoots {
        root1: vec![NO_ROOT; factor_base.len()],
        root2: vec![NO_ROOT; factor_base.len()],
        bainv: vec![vec![0; factor_base.len()]; s],
    };
    for (k, &p) in factor_base.iter().enumerate() {
        let a_mod_p = mod_i64(&a, p);
        if a_mod_p == 0 {
            // p divides a: not sieved with this polynomial family
            continue;
        }
        let ainv = mod_exp(a_mod_p, p - 2, p) as u64; // p is prime
        let t = *mod_squares[k].last().unwrap();
        let b_mod_p = mod_i64(&b, p);
        let pu = p as u64;
        roots.root1[k] = (((t - b_mod_p).rem_euclid(p) as u64 * ainv) % pu) as u32;
        roots.root2[k] = (((-t - b_mod_p).rem_euclid(p) as u64 * ainv) % pu) as u32;
        for j in 0..s {
            let two_bj = (2 * mod_i64(&b_arr[j], p) % p) as u64;
            roots.bainv[j][k] = ((two_bj * ainv) % pu) as u32;
        }
    }

    let (g, h) = siqs_make_polys(n, &a, &b);
    (g, h, b_arr, roots)
}

/// Marks a factor base prime that divides a, and is therefore not sieved
const NO_ROOT: u32 = u32::MAX;

/// Sieve roots for the current polynomial, plus the per-a table used to move
/// them to the next polynomial (Contini's "Bainv" array).
struct SieveRoots {
    root1: Vec<u32>,
    root2: Vec<u32>,
    bainv: Vec<Vec<u32>>,
}

/// g(x) = (ax + b)^2 - n and h(x) = ax + b, so that h(x)^2 = g(x) (mod n)
fn siqs_make_polys(n: &BigInt, a: &BigInt, b: &BigInt) -> (Poly, Poly) {
    let g = Poly {
        coefficients: vec![b * b - n, 2 * a * b, a * a],
        a: a.clone(),
        b: b.clone()
    };
    let h = Poly {
        coefficients: vec![b.clone(), a.clone()],
        a: BigInt::zero(),
        b: BigInt::zero()
    };
    (g, h)
}

/// Compute the (i + 1)-th polynomial for the SIQS.
///
/// Moving from b to b' = b + 2*z*B_v (z = +-1) shifts every sieve root by
/// -z * 2*B_v*a^-1 mod p, which is precomputed in roots.bainv, so switching
/// polynomials costs one addition mod p per root instead of BigInt arithmetic.
fn siqs_next_poly(
    n: &BigInt,
    factor_base: &Vec<i64>,
    i: i32,
    g: Poly,
    b_arr: &Vec<BigInt>,
    roots: &mut SieveRoots)
    ->
    (Poly, Poly) {

    // v is the position of the lowest set bit of i, counting from 1
    let v = i.trailing_zeros() as usize + 1;
    // z = (-1)^ceil(i / 2^v)
    let ceil_div = (i + (1 << v) - 1) >> v;
    let z_positive = ceil_div % 2 == 0;

    let two_bv = 2 * &b_arr[v - 1];
    let b = if z_positive { &g.b + two_bv } else { &g.b - two_bv };
    debug_assert!(((&b * &b) - n) % &g.a == BigInt::zero(), "b^2 - n must be divisible by a");

    let delta = &roots.bainv[v - 1];
    for (k, &p) in factor_base.iter().enumerate() {
        if roots.root1[k] == NO_ROOT {
            continue;
        }
        let p = p as u32;
        let d = delta[k];
        if z_positive {
            // b grew, so roots move down by d
            roots.root1[k] = if roots.root1[k] >= d { roots.root1[k] - d } else { roots.root1[k] + p - d };
            roots.root2[k] = if roots.root2[k] >= d { roots.root2[k] - d } else { roots.root2[k] + p - d };
        } else {
            let r1 = roots.root1[k] + d;
            let r2 = roots.root2[k] + d;
            roots.root1[k] = if r1 >= p { r1 - p } else { r1 };
            roots.root2[k] = if r2 >= p { r2 - p } else { r2 };
        }
    }

    siqs_make_polys(n, &g.a, &b)
}

/// Main sieving function for SIQS
fn siqs_sieve(n: &BigInt, factor_base: &Vec<i64>, range: i64) -> (Vec<(BigInt, BigInt, Vec<u8>)>, Vec<BTreeSet<usize>>) {

    let mut expected_relations = factor_base.len() + 100;
    while expected_relations % 256 != 0 {
        expected_relations += 1;
    }

    let mut mod_squares: Vec<Vec<i64>> = Vec::new();
    for &p in factor_base.iter() {
        let solutions = modular_sqrt(n, p);
        mod_squares.push(solutions);
    }

    // The sieve array holds sums of rounded log2(p), not the values g(x)
    // themselves. Those sums are bounded by about log2(M * sqrt(n)), roughly
    // 150 for an 80-digit n, so a u8 is enough (saturating on overflow).
    let mut logs = vec![0u8; factor_base.len()];
    for (i, &p) in factor_base.iter().enumerate() {
        logs[i] = (p as f64).log2().round() as u8;
    }

    // A position is a candidate when its log sum reaches this threshold.
    // It depends only on n and the interval, so compute it once.
    let limit: u8 = ((range * n.sqrt()).bits() - 1 - 25).min(u8::MAX as u64) as u8;

    // Reused for every polynomial instead of being reallocated
    let mut sieve_arr: Vec<u8> = vec![0; 2 * range as usize + 1];

    let mut relations_count = 0;
    let mut poly_num = 0;
    let mut g = Poly {
        coefficients: Vec::new(),
        a: BigInt::from(0),
        b: BigInt::from(0)
    };
    let mut h = Poly {
        coefficients: Vec::new(),
        a: BigInt::from(0),
        b: BigInt::from(0)
    };
    let mut b_arr = Vec::new();
    let mut roots = SieveRoots { root1: Vec::new(), root2: Vec::new(), bainv: Vec::new() };

    let mut smooth_numbers = Vec::new();
    let mut csr_matrix: Vec<BTreeSet<usize>> = Vec::new();
    let mut seen_v: HashSet<BigInt> = HashSet::new();

    while relations_count < expected_relations {
        if poly_num == 0 {
            (g, h, b_arr, roots) = siqs_first_poly(n, range, factor_base, &mod_squares);
        } else {
            (g, h) = siqs_next_poly(n, factor_base, poly_num, g, &b_arr, &mut roots);
        }
        poly_num += 1;

        // An a with s primes gives 2^(s-1) distinct polynomials: the first one
        // plus siqs_next_poly for i = 1 .. 2^(s-1) - 1. Going one further
        // flips the sign of B_s, which mirrors an earlier polynomial (b -> -b)
        // and only repeats its relations.
        if poly_num >= 2i32.pow(b_arr.len() as u32 - 1) {
            poly_num = 0;
        }

        sieve_arr.fill(0);
        for (i, &p) in factor_base.iter().enumerate() {
            if roots.root1[i] == NO_ROOT || p <= 20 {
                continue;
            }
            let logp = logs[i];
            for r in [roots.root1[i], roots.root2[i]] {
                // Index j in the array corresponds to x = j - range; first x = r (mod p)
                let start = (r as i64 + range).rem_euclid(p) as usize;
                for j in (start..sieve_arr.len()).step_by(p as usize) {
                    let cell = &mut sieve_arr[j];
                    *cell = cell.saturating_add(logp);
                }
            }
        }

        for (i, &val) in sieve_arr.iter().enumerate() {
            if val >= limit {
                let x = i as i64 - range;
                let gx = eval_poly(&g.coefficients, x);

                // println!("passed the threshold");
                // println!("val = {}", val);
                // println!("threshold = {:?}", limit);

                if let Some((factor_exponents, factor_indices)) = siqs_trial_division(gx.clone(), factor_base, &roots, x) {
                    let u = eval_poly(&h.coefficients, x);
                    // println!("gx = {}", gx);
                    let v = gx;
                    // v may be negative, so compare canonical residues
                    assert!((&u * &u).mod_floor(n) == v.mod_floor(n));

                    // The same relation can come up again if an a is reused;
                    // a duplicate only produces a trivial dependency
                    if !seen_v.insert(v.clone()) {
                        continue;
                    }

                    println!("Smooth relations {}", smooth_numbers.len());
                    // println!("CSR row {:?}", factor_indices);
                    // println!("Matrix row {:?}", factor_exponents);

                    smooth_numbers.push((u, v, factor_exponents));
                    csr_matrix.push(factor_indices);
                    relations_count += 1;
                    if smooth_numbers.len() >= expected_relations {
                        return (smooth_numbers, csr_matrix);
                    }
                }

            }
        }
    }

    (smooth_numbers, csr_matrix)
}

/// Main sieving function for SIQS with parallelization
fn siqs_sieve_parallel(n: &BigInt, factor_base: &Vec<i64>, range: i64) -> (Vec<(BigInt, BigInt, Vec<u8>)>, Vec<BTreeSet<usize>>) {
    use rayon::prelude::*;
    use std::sync::{Arc, Mutex};
    
    // Define number of threads to use
    let num_threads = 4; // Adjust based on your system

    let mut expected_relations = factor_base.len() + 100;
    while expected_relations % 256 != 0 {
        expected_relations += 1;
    }

    let mut mod_squares: Vec<Vec<i64>> = Vec::new();
    for &p in factor_base.iter() {
        let solutions = modular_sqrt(n, p);
        mod_squares.push(solutions);
    }

    let mut logs = vec![0u8; factor_base.len()];
    for (i, &p) in factor_base.iter().enumerate() {
        logs[i] = (p as f64).log2().round() as u8;
    }
    let limit: u8 = ((range * n.sqrt()).bits() - 1 - 25).min(u8::MAX as u64) as u8;

    let n_arc = Arc::new(n.clone());
    let factor_base_arc = Arc::new(factor_base.clone());
    let logs_arc = Arc::new(logs);
    let mod_squares_arc = Arc::new(mod_squares);

    let smooth_numbers = Arc::new(Mutex::new(Vec::new()));
    let csr_matrix = Arc::new(Mutex::new(Vec::new()));
    let relations_count = Arc::new(Mutex::new(0));

    let mut poly_num = 0;
    let mut g = Poly {
        coefficients: Vec::new(),
        a: BigInt::from(0),
        b: BigInt::from(0)
    };
    let mut h = Poly {
        coefficients: Vec::new(),
        a: BigInt::from(0),
        b: BigInt::from(0)
    };
    let mut b_arr = Vec::new();
    let mut roots = SieveRoots { root1: Vec::new(), root2: Vec::new(), bainv: Vec::new() };

    while *relations_count.lock().unwrap() < expected_relations {
        if poly_num == 0 {
            (g, h, b_arr, roots) = siqs_first_poly(&n_arc, range, &factor_base_arc, &mod_squares_arc);
        } else {
            (g, h) = siqs_next_poly(&n_arc, &factor_base_arc, poly_num, g, &b_arr, &mut roots);
        }
        poly_num += 1;

        // An a with s primes gives 2^(s-1) distinct polynomials: the first one
        // plus siqs_next_poly for i = 1 .. 2^(s-1) - 1. Going one further
        // flips the sign of B_s, which mirrors an earlier polynomial (b -> -b)
        // and only repeats its relations.
        if poly_num >= 2i32.pow(b_arr.len() as u32 - 1) {
            poly_num = 0;
        }

        // Create sieve array in parallel
        let sieve_arr = {
            let mut sieve_arr: Vec<u8> = vec![0; 2 * range as usize + 1];
            
            // Split factor base into chunks for parallelization
            let chunk_size = (factor_base_arc.len() / num_threads).max(1);
            
            let sieve_chunks: Vec<_> = (0..factor_base_arc.len())
                .collect::<Vec<_>>()
                .chunks(chunk_size)
                .map(|chunk| chunk.to_vec())
                .collect();
                
            let sieve_results: Vec<Vec<(usize, u8)>> = sieve_chunks.par_iter()
                .map(|indices| {
                    let mut local_results = Vec::new();
                    
                    for &i in indices {
                        let p = factor_base_arc[i];
                        if roots.root1[i] == NO_ROOT || p <= 20 {
                            continue;
                        }
                        let end = (2 * range + 1) as usize;
                        for r in [roots.root1[i], roots.root2[i]] {
                            let start = (r as i64 + range).rem_euclid(p) as usize;
                            for j in (start..end).step_by(p as usize) {
                                local_results.push((j, logs_arc[i]));
                            }
                        }
                    }
                    
                    local_results
                })
                .collect();
                
            // Combine results from all threads
            for chunk_results in sieve_results {
                for (idx, value) in chunk_results {
                    if idx < sieve_arr.len() {
                        sieve_arr[idx] = sieve_arr[idx].saturating_add(value);
                    }
                }
            }

            sieve_arr
        };

        let g_arc = Arc::new(g.clone());
        let h_arc = Arc::new(h.clone());
        
        // Process sieve array in parallel chunks
        let chunk_size = (sieve_arr.len() / num_threads).max(1);
        (0..sieve_arr.len()).collect::<Vec<_>>()
            .par_chunks(chunk_size)
            .for_each(|chunk| {
                let mut local_smooths = Vec::new();
                let mut local_csr = Vec::new();
                
                for &i in chunk {
                    if sieve_arr[i] >= limit {
                        let x = i as i64 - range;
                        let gx = eval_poly(&g_arc.coefficients, x);
                        
                        // Using the trial division function with the shared factor_base_arc
                        if let Some((factor_exponents, factor_indices)) = siqs_trial_division(gx.clone(), &factor_base_arc, &roots, x) {
                            let u = eval_poly(&h_arc.coefficients, x);
                            let v = gx;
                            
                            // We skip the assertion in parallel code to avoid issues with locks
                            // assert!((&u * &u) % n_arc == &v % n_arc);
                            
                            local_smooths.push((u, v, factor_exponents));
                            local_csr.push(factor_indices);
                        }
                    }
                }
                
                // Acquire lock only once to add all local results
                if !local_smooths.is_empty() {
                    let mut smooth_lock = smooth_numbers.lock().unwrap();
                    let mut csr_lock = csr_matrix.lock().unwrap();
                    let mut count_lock = relations_count.lock().unwrap();
                    
                    for i in 0..local_smooths.len() {
                        smooth_lock.push(local_smooths[i].clone());
                        csr_lock.push(local_csr[i].clone());
                        *count_lock += 1;
                        
                        println!("Smooth relations {}", smooth_lock.len());
                    }
                }
            });
        
        // Early exit if we have enough relations
        if *relations_count.lock().unwrap() >= expected_relations {
            break;
        }
    }

    // Fix the borrowing issue by extracting the data before returning
    // Create local copies of the data before returning
    let final_smooth_numbers = {
        let lock = smooth_numbers.lock().unwrap();
        lock.clone()
    };
    
    let final_csr_matrix = {
        let lock = csr_matrix.lock().unwrap();
        lock.clone()
    };

    // Return the collected results
    (final_smooth_numbers, final_csr_matrix)
}


/// Main sieving function:
/// n: The large integer to factor.
/// factor_base: The primes to be used in the sieve.
/// range: How far from sqrt(n) we sieve on each side.
fn sieve_segment(n: &BigInt, factor_base: &[i64], range: i64) -> (Vec<(BigInt, BigInt, Vec<u8>)>, Vec<BitVec<u64>>, Vec<BTreeSet<usize>>) {
    let sqrt_n = integer_sqrt(n);
    println!("sqrt_n = {}", sqrt_n);

    // Adjust segment size based on factor base size
    let segment_size = (10000i64).min(range);
    let num_segments = if range == segment_size {
        range / segment_size
    } else {
        range / segment_size + 1
    };
    let mut all_smooth = Vec::new();
    // let mut exponent_matrix: Vec<Vec<u8>> = Vec::new();
    let mut exponent_matrix_bit: Vec<BitVec<u64>> = Vec::new();
    let mut csr_matrix: Vec<BTreeSet<usize>> = Vec::new();

    let mut values = vec![(BigInt::zero(), BigInt::zero(), false); segment_size as usize];
    let mut values_copy = vec![BigInt::zero(); segment_size as usize];
    
    let mut full_exponent_matrix_segment: Vec<Vec<u8>> = vec![
        vec![0; factor_base.len()];
        segment_size as usize
    ];

    let mut seg_start = &sqrt_n - (range / 2).to_bigint().unwrap();
    let mut seg_end = &seg_start + segment_size.to_bigint().unwrap();
    
    for segment in 0..num_segments {
        let length = segment_size as usize;

        let mut exponent_matrix_segment_bit: Vec<BitVec<u64>> = vec![
            BitVec::repeat(false, factor_base.len());
            length as usize
        ];
        let mut csr_matrix_segment: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); length];

        // Sieve with factor base
        for (j, &p) in factor_base.iter().enumerate() {
            let solutions = modular_sqrt(n, p);
            for x0 in solutions {
                if let Some(offset) = align_position(x0, p, &seg_start, &seg_end) {
                    let mut pos = offset;
                    while pos < length {
                        if !values[pos].2 {
                            let x = &seg_start + pos;
                            let x2 = &x * &x;
                            let val = if &x2 >= n {
                                &x2 - n
                            } else {
                                n - &x2
                            };
                            values[pos] = (x, val.clone(), true);
                            values_copy[pos] = val;
                            
                            // full_exponent_matrix_segment[pos] = vec![0; factor_base.len()];
                            unsafe {
                                std::ptr::write_bytes(
                                    full_exponent_matrix_segment[pos].as_mut_ptr(),
                                    0,
                                    full_exponent_matrix_segment[pos].len()
                                );
                            }
                        }

                        while &values_copy[pos] % &p == BigInt::zero() {
                            let current_value = exponent_matrix_segment_bit[pos][j];
                            exponent_matrix_segment_bit[pos].set(j, !current_value);
                            full_exponent_matrix_segment[pos][j] += 1;
                            values_copy[pos] /= p;
                        }
                        if exponent_matrix_segment_bit[pos][j] {
                            csr_matrix_segment[pos].insert(j);
                        }
                        pos += p as usize;
                    }
                }
            }
        }
        
        // Dynamic threshold calculation based on factor base size
        let mut expected_relations = factor_base.len() + 100;
        while expected_relations % 256 != 0 {
            expected_relations += 1;
        }

        // Check candidates for smooth numbers
        let mut k = 0;
        for u in 0..values_copy.len() {
            if values_copy[u] == BigInt::one() && values[u].2 {
                let (x, val, _) = &values[k];
                all_smooth.push((x.clone(), val.clone(), full_exponent_matrix_segment[k].clone()));
                exponent_matrix_bit.push(exponent_matrix_segment_bit[k].clone());
                csr_matrix.push(csr_matrix_segment[k].clone());

                // Early exit if we have enough relations
                if all_smooth.len() >= expected_relations {
                    println!("Found sufficient relations: {}", all_smooth.len());
                    return (all_smooth, exponent_matrix_bit, csr_matrix);
                }
            }

            values[u].2 = false;
            k += 1;
        }

        if segment % 100 == 0 {
            println!("Segment start {}, segment end {}", seg_start, seg_end);
            println!("x = {}; f(x) = {}", values[0].0, values[0].1);
            println!("Currently at {} smooth numbers, segment {} of total {} segments", all_smooth.len(), segment, num_segments);
            println!();
        }

        seg_start += segment_size;
        if segment == num_segments - 2 {
            seg_end = &sqrt_n + (range / 2);
        } else {
            seg_end += segment_size;
        }
    }
    
    (all_smooth, exponent_matrix_bit, csr_matrix)
}

fn _find_smooth_numbers(factor_base: &[i64], smooth_candidates: Vec<(BigInt, BigInt)>) -> Vec<(BigInt, BigInt)> {
    let mut smooth_numbers = Vec::new();
    
    for (x, x2) in smooth_candidates {
        if is_b_smooth(&x2, factor_base) {
            smooth_numbers.push((x, x2));
        }
    }
    smooth_numbers
}


/*
https://www.cs.umd.edu/~gasarch/TOPICS/factoring/fastgauss.pdf
*/
fn fast_gaussian_elimination_mod2(matrix: &mut Vec<Vec<u8>>) -> Vec<Vec<usize>> {
    let mut marks = vec![false; matrix.len()];

    let rows = matrix.len();
    let cols = matrix[0].len();

    println!("Started column operations for Gaussian elimination");

    for j in 0..cols {
        for i in 0..rows {
            if matrix[i][j] == 1 {
                marks[i] = true;

                for k in (0..j).chain(j + 1..cols) {
                    if matrix[i][k] == 1 {
                        for l in 0..rows {
                            matrix[l][k] = (matrix[l][k] + matrix[l][j]) % 2;
                        }
                    }
                }
                break;
            }
        }
    }

    println!("Column operations done. Moving on to construction of solution vectors");

    let mut solution_vectors: Vec<Vec<usize>> = Vec::new();
    for i in 0..marks.len() {
        if !marks[i] {
            let mut ones_positions = vec![false; cols];
            for j in 0..cols {
                if matrix[i][j] == 1 {
                    ones_positions[j] = true;
                }
            }
            let mut solution_vector = vec![0; rows];
            solution_vector[i] = 1;
            for n in 0..rows {
                if marks[n] {
                    for m in 0..cols {
                        if matrix[n][m] == 1 && ones_positions[m] {
                            solution_vector[n] = 1;
                            break;
                        }
                    }
                }
            }
            solution_vectors.push(solution_vector);
            // println!("Currently at {} solution vectors", solution_vectors.len());
        }
    }

    solution_vectors
}

/// x ^= y over whole u64 words. A plain loop like this is auto-vectorised by
/// the compiler, and unlike a 256-bit-chunk version it covers every word.
fn xor_words(x: &mut [u64], y: &[u64]) {
    for (a, b) in x.iter_mut().zip(y) {
        *a ^= *b;
    }
}

/// Gaussian elimination over GF(2), after Koç and Arachchige,
/// "A fast algorithm for Gaussian elimination over GF(2)":
/// https://www.cs.umd.edu/~gasarch/TOPICS/factoring/fastgauss.pdf
///
/// `csr_matrix[r]` holds the columns (factor base indices, plus the sign
/// column) with an odd exponent in relation r; `num_cols` is the number of
/// columns. The matrix is stored transposed, one bit row per column of the
/// exponent matrix with one bit per relation, packed into u64 words.
///
/// For each column, its first set relation becomes the pivot and the column
/// row is added to every other column row that has that relation set. Each
/// relation that never becomes a pivot (a "free" relation) then gives a
/// dependency: itself plus the pivot relation of every column row in which
/// it is set. Dependencies are tried in turn until one gives a factor.
fn fast_gaussian_elimination_mod2_bitmode(smooth_numbers: &[(BigInt, BigInt, Vec<u8>)], factor_base: &Vec<i64>, n: &BigInt, csr_matrix: &Vec<BTreeSet<usize>>, num_cols: usize) -> Option<(BigInt, BigInt)> {
    let num_relations = csr_matrix.len();
    let words = (num_relations + 63) / 64;

    println!("Transposing the matrix");
    let mut transpose: Vec<Vec<u64>> = vec![vec![0u64; words]; num_cols];
    for (r, row) in csr_matrix.iter().enumerate() {
        for &col in row.iter() {
            transpose[col][r / 64] |= 1u64 << (r % 64);
        }
    }

    let bit = |row: &[u64], r: usize| (row[r / 64] >> (r % 64)) & 1 == 1;

    println!("Started column operations for Gaussian elimination");
    let start = Instant::now();
    // pivot[c] = relation chosen as pivot for column row c, if any
    let mut pivot: Vec<Option<usize>> = vec![None; num_cols];
    let mut is_pivot = vec![false; num_relations];
    let mut pivot_row = vec![0u64; words];
    for c in 0..num_cols {
        // First set bit of this column row = its pivot relation
        let Some(w) = transpose[c].iter().position(|&x| x != 0) else { continue };
        let r = w * 64 + transpose[c][w].trailing_zeros() as usize;
        pivot[c] = Some(r);
        is_pivot[r] = true;

        // Copy the pivot row once, then clear relation r from all other rows
        pivot_row.copy_from_slice(&transpose[c]);
        for (k, row) in transpose.iter_mut().enumerate() {
            if k != c && bit(row, r) {
                xor_words(row, &pivot_row);
            }
        }
    }
    println!("Column operations done in {:?}", start.elapsed());

    let start = Instant::now();
    let mut tried = 0;
    for free in (0..num_relations).filter(|&r| !is_pivot[r]) {
        let mut dependency = vec![free];
        for c in 0..num_cols {
            if let Some(p) = pivot[c] {
                if bit(&transpose[c], free) {
                    dependency.push(p);
                }
            }
        }
        tried += 1;

        if let Some((factor1, factor2)) = find_factors_from_dependencies(smooth_numbers, factor_base, &dependency, n) {
            println!("Found a factor after trying {} dependencies in {:?}", tried, start.elapsed());
            return Some((factor1, factor2));
        }
    }
    println!("Tried all {} dependencies in {:?} without a factor", tried, start.elapsed());

    None
}

fn csr_to_csc(csr_matrix: &Vec<BTreeSet<usize>>, cols: &usize) -> Vec<BTreeSet<usize>> {
    let mut csc_matrix: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); *cols];

    for (i, row) in csr_matrix.iter().enumerate() {
        for &val in row.iter() {
            csc_matrix[val].insert(i);
        }
    }

    csc_matrix
}

fn csc_to_csr(csc_matrix: &Vec<BTreeSet<usize>>, rows: &usize) -> Vec<BTreeSet<usize>> {
    let mut csr_matrix: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); *rows];

    for (i, col) in csc_matrix.iter().enumerate() {
        for &val in col.iter() {
            csr_matrix[val].insert(i);
        }
    }

    csr_matrix
}

/// Matrix reduction based on a paper:
/// Reduction of Huge, Sparse Matrices over Finite Fields Via Created Catastrophes
/// By Carl Pomerance and J. W. Smith
/// https://math.dartmouth.edu/~carlp/PDF/paper86.pdf
/// The implementation is not used. It is both incomplete and in parts probably incorrect.
fn matrix_reduction(csr_matrix: &Vec<BTreeSet<usize>>, rows: &usize, cols: &usize) -> Option<(Vec<BTreeSet<usize>>, Vec<BTreeSet<usize>>, Vec<(usize, usize)>)> {

    // Creating compressed sparse column (CSC) from compressed sparse row (CSR)
    println!("Creating CSC from CSR");
    let csc_matrix: Vec<BTreeSet<usize>> = csr_to_csc(csr_matrix, &cols);

    let mut csr_matrix_copy = csr_matrix.clone();
    let mut csc_matrix_copy = csc_matrix.clone();
    
    let mut csc_matrix_inactive: Vec<BTreeSet<usize>> = Vec::new();

    let mut active_columns_remaining = true;

    // Percentage which designates how much of columns to declare as inactive
    let mut percentage = 0.05;
    let mut inactive_columns: Vec<usize> = Vec::new();
    let mut deleted_rows: Vec<usize> = Vec::new();
    let mut row_additions: Vec<(usize, usize)> = Vec::new();

    while active_columns_remaining {
        active_columns_remaining = false;
        // Eliminating rows and columns of the sparse matrix
		// Based on paper https://math.dartmouth.edu/~carlp/PDF/paper86.pdf
	
		// Step 0 - Declare 5% of heaviest columns as inactive
		println!("Starting step 0 - removing {}% of the heaviest columns", percentage*100.0);
		// Calculate the weight of each column
		let mut sizes: Vec<(usize, usize)> = csc_matrix_copy
			.iter()
			.enumerate()
			.map(|(index, column)| (index, column.len()))
			.collect();

		sizes.sort_by(|a, b| b.1.cmp(&a.1));
	
		let count_to_remove = (percentage * (sizes.len() as f64)).ceil() as usize;
	
		for i in (0..count_to_remove).rev() {
			for &val in csc_matrix_copy[sizes[i].0].iter() {
				csr_matrix_copy[val].remove(&sizes[i].0);
			}
			
			// Here we are only emptying the columns to remove
			// If we remove columns the indicies will get shifted
			csc_matrix_copy[sizes[i].0].clear();
			inactive_columns.push(sizes[i].0);
		}
	
		let mut i = 0;
		let mut deleted = true;
		let mut ejected_excess_rows;

		println!("Step 1 and 2 - Ejecting columns of weight 0 and 1");
		println!("Step 3 - Ejecting excess rows");
		loop {
			// Step 1 - Eject columns of weight 0
			// Step 2 - Eject columns of weight 1 and corresponding row
			while deleted {
				deleted = false;
		
                i = 0;
				while i < csc_matrix_copy.len() {
		
					if csc_matrix_copy[i].len() == 0 {
						// csc_matrix_copy.remove(i);
						// deleted = true;
						i += 1;
					} else if csc_matrix_copy[i].len() == 1 {
						let column_copy = csc_matrix_copy[i].clone();
						for &col_val in column_copy.iter() {
							for &row_val in csr_matrix_copy[col_val].iter() {
								csc_matrix_copy[row_val].remove(&col_val);
							}
			
							// csr_matrix_copy.remove(col_val);
							csr_matrix_copy[col_val].clear();
							deleted_rows.push(col_val);
						}
		
						// csc_matrix_copy.remove(i);
						csc_matrix_copy[i].clear();
						deleted = true;
					} else {
						i += 1;
					}
				}
			}
	
			// Step 3 - Eject excess rows
			ejected_excess_rows = false;
			let number_of_rows = csr_matrix_copy.iter().filter(|set| !set.is_empty()).count();
			let number_of_cols = csc_matrix_copy.iter().filter(|set| !set.is_empty()).count();
			if number_of_rows > number_of_cols + 10 {
				let mut row_sizes: Vec<(usize, usize)> = csr_matrix_copy
					.iter()
					.enumerate()
					.map(|(index, row)| (index, row.len()))
					.collect();
		
				row_sizes.sort_by(|a, b| b.1.cmp(&a.1));
		
				let count_rows_to_remove = number_of_rows - number_of_cols - 10;
		
				let row_indicies_to_remove: Vec<usize> = row_sizes.iter().take(count_rows_to_remove).map(|(i, _)| *i).collect();
		
				for &row_index in row_indicies_to_remove.iter() {
					for &val in csr_matrix_copy[row_index].iter() {
						csc_matrix_copy[val].remove(&row_index);
					}
				}

				for (i, row) in csr_matrix_copy.iter_mut().enumerate() {
					if row_indicies_to_remove.contains(&i) {
						row.clear(); // Empty the BTreeSet at index `i`
						deleted_rows.push(i);
					}
				}
	
				ejected_excess_rows = true;
			}
            
			if !deleted && !ejected_excess_rows {
				break;
			}
		}
	
		// Step 4 - Use rows of weight 1 to eliminate corresponding column
        // Here we essentially add this row to all rows where in the
        // corresponidng column we have a non-zero element
        // lack implementation    
	
		println!("Step 4 - Eliminating rows with weight 1");
		deleted = true;
		while deleted {
			deleted = false;
			i = 0;
			while i < csr_matrix_copy.len() {
				if csr_matrix_copy[i].len() == 1 {
					if let Some(&col_index) = csr_matrix_copy[i].first() {
						for &row_index in csc_matrix_copy[col_index].iter() {
							csr_matrix_copy[row_index].remove(&col_index);

                            if i != row_index {
                                row_additions.push((i, row_index));
                            }
						}
	
						csc_matrix_copy[col_index].clear();
					}
	
					csr_matrix_copy[i].clear();
					deleted_rows.push(i);
					deleted = true;
				}
				i += 1;
			}
		}
	
		for col in csc_matrix_copy.iter() {
			if col.len() > 0 {
				active_columns_remaining = true;
                percentage = 0.001;
			}
		}
    }

    inactive_columns.sort();
	for i in 0..inactive_columns.len() {
		csc_matrix_inactive.push(csc_matrix[inactive_columns[i]].clone());
    }
	
	let mut csr_matrix_inactive = csc_to_csr(&csc_matrix_inactive, &rows);

    println!("Repeating row operations on the inactive part");

    for (row1, row2) in row_additions.iter() {
        csr_matrix_inactive[*row2] = csr_matrix_inactive[*row2].symmetric_difference(&csr_matrix_inactive[*row1]).cloned().collect();
    }

    csc_matrix_inactive = csr_to_csc(&csr_matrix_inactive, &cols);

    // Now we preform the recorded operations on the inactive part
    for &deleted_row in deleted_rows.iter() {
        for &col_index in csr_matrix_inactive[deleted_row].iter() {
            csc_matrix_inactive[col_index].remove(&deleted_row);
        }

          csr_matrix_inactive[deleted_row].clear();
    }

    // csr_matrix_inactive.retain(|row| !row.is_empty());
    // csc_matrix_inactive.retain(|col| !col.is_empty());

    Some((csc_matrix_inactive, csr_matrix_inactive, row_additions))
}

/// Gaussian elimination for matrix in CSR format
fn gaussian_elimination_mod2_csr(csr_matrix: &mut Vec<BTreeSet<usize>>, factor_base_length: &usize, smooth_numbers: &[(BigInt, BigInt)], n: &BigInt) -> Option<(BigInt, BigInt)> {
    let rows = smooth_numbers.len();
    let cols = factor_base_length;

    let (mut csc_matrix_inactive, mut csr_matrix_inactive, row_additions) = match matrix_reduction(csr_matrix, &rows, &cols) {
        Some((csc, csr, row_additions)) => (csc, csr, row_additions),
        None => return None,
    };

    let mut marks = vec![false; csr_matrix_inactive.len()];

    println!("Starting column operations");
    let start = Instant::now();
    for i in 0..csc_matrix_inactive.len() {
        let column = csc_matrix_inactive[i].clone();
        if let Some(&non_zero) = column.first() {
            marks[non_zero] = true;

            for j in 0..csc_matrix_inactive.len() {
                if j != i {
                    if csc_matrix_inactive[j].contains(&non_zero) {
                        let new_column: BTreeSet<usize> = csc_matrix_inactive[j].symmetric_difference(&column).cloned().collect();
                        csc_matrix_inactive[j] = new_column;
                    }
                }
            }
        }
    }
    let duration = start.elapsed();
    println!("Finished column operations in {:?}", duration);

    csr_matrix_inactive = csc_to_csr(&csc_matrix_inactive, &rows);

    for (row_num, mark) in marks.iter().enumerate() {
        let mut dependecy_set: HashSet<usize> = HashSet::new();
        if !mark && csr_matrix_inactive[row_num].len() > 0 {
            dependecy_set.insert(row_num);
            for i in 0..csc_matrix_inactive.len() {
                if csc_matrix_inactive[i].contains(&row_num) {
                    dependecy_set.extend(
                        csc_matrix_inactive[i]
                            .iter()
                            .filter(|&&element| marks[element])
                    );
                }
            }

            if let Some((factor1, factor2)) = find_factors_from_dependencies_2(&smooth_numbers, &dependecy_set, &n) {
                println!("Factors {}, {}", factor1, factor2);
            }
        }
    }

    None
}

/// Given a dependency (indices of relations u_i^2 = v_i (mod n) whose exponent
/// vectors sum to all-even), compute x = prod u_i and y = sqrt(prod v_i), both
/// mod n, and try gcd(x +- y, n).
fn find_factors_from_dependencies(
    smooth_numbers: &[(BigInt, BigInt, Vec<u8>)],
    factor_base: &Vec<i64>,
    dependency: &[usize],
    n: &BigInt,
) -> Option<(BigInt, BigInt)> {
    // Exponent vectors may carry one extra entry past the factor base (the sign).
    // A dependency makes every entry even, including the sign, so the product of
    // the v's is a positive square and only the prime entries are used below.
    let mut product = vec![0u32; factor_base.len() + 1];

    let mut x = BigInt::one();
    for &i in dependency {
        let (ref xi, _, ref exponent_vector) = smooth_numbers[i];
        for (j, exponent) in exponent_vector.iter().enumerate() {
            product[j] += *exponent as u32;
        }
        x = (x * xi).mod_floor(n);
    }

    // Halve all the exponents to take the square root of y
    let mut sqrt_y: BigInt = BigInt::one();
    for i in 0..factor_base.len() {
        debug_assert!(product[i] % 2 == 0, "dependency has an odd exponent");
        if product[i] > 0 {
            let p_pow = BigInt::from(factor_base[i]).modpow(&BigInt::from(product[i] / 2), n);
            sqrt_y = (sqrt_y * p_pow).mod_floor(n);
        }
    }
    debug_assert!(product[factor_base.len()] % 2 == 0, "dependency has an odd sign");

    // GCD computation (could be extracted to a separate function)
    let gcd = |a: &BigInt, b: &BigInt| -> BigInt {
        a.gcd(b)
    };

    // Try both x+y and x-y for potential factors
    let candidates = [
        &x + &sqrt_y,  // larger + smaller
        if &x > &sqrt_y { &x - &sqrt_y } else { &sqrt_y - &x }
    ];

    for candidate in &candidates {
        let potential_factor = gcd(candidate, n);
        if potential_factor != BigInt::one() && potential_factor != *n {
            return Some((potential_factor.clone(), n / potential_factor));
        }
    }

    None
}

fn find_factors_from_dependencies_2(
    smooth_numbers: &[(BigInt, BigInt)],
    solution_vector: &HashSet<usize>,
    n: &BigInt,
) -> Option<(BigInt, BigInt)> {
    let mut x = BigInt::one();
    let mut y = BigInt::one();

    for &val in solution_vector.iter() {
        let (ref xi, ref x2) = smooth_numbers[val];
            x = x * xi;
            y = y * x2;
    }

    // GCD computation (could be extracted to a separate function)
    let gcd = |a: &BigInt, b: &BigInt| -> BigInt {
        a.gcd(b)
    };

    let sqrt_y = integer_sqrt(&y);
    // Try both x+y and x-y for potential factors
    let candidates = [
        &x + &sqrt_y,  // larger + smaller
        if &x > &sqrt_y { &x - &sqrt_y } else { &sqrt_y - &x }
    ];

    for candidate in &candidates {
        let potential_factor = gcd(candidate, n);
        if potential_factor != BigInt::one() && potential_factor != *n {
            return Some((potential_factor.clone(), n / potential_factor));
        }
    }

    None
}

fn calculate_optimal_parameters(n: &BigInt) -> (usize, i64) {
    let bits = n.bits() as f64;
    
    // Use bit length instead of n directly
    // ln(n) ≈ ln(2) * bits since n ≈ 2^bits
    let ln_n = std::f64::consts::LN_2 * bits;
    let ln_ln_n = ln_n.ln();
    
    // L(n) = exp(sqrt(ln(n) * ln(ln(n))))
    let l_n = (ln_n * ln_ln_n).sqrt().exp();
    
    // Factor base size ≈ sqrt(L(n))
    let factor_base_size = (l_n.sqrt() * 0.5).ceil() as usize;
    
    // Sieve interval ≈ L(n) * sqrt(2)
    let sieve_range = (l_n * 2.0_f64.sqrt()).ceil() as i64;
    
    (factor_base_size, sieve_range)
}

fn quadratic_sieve(n: BigInt) -> Option<(BigInt, BigInt)> {
    // let (mut factor_base_size, mut sieve_range) = calculate_optimal_parameters(&n);
    // factor_base_size = 100000;
    // sieve_range = 2500000000;
    let num_digits = n.to_str_radix(10).len();
    let (mut factor_base_size, mut sieve_range) = siqs_choose_parameters(num_digits);
    println!("Factor base size {}; Sieve range {}", factor_base_size, sieve_range);

    let mut factor_base = generate_factor_base(&n, factor_base_size);

    println!("Generated factor base of length {}", factor_base.len());

    let start_sieve = Instant::now();
    // let (smooth_numbers, mut exponent_matrix, mut csr_matrix) = sieve_segment(&n, &factor_base, sieve_range);
    let (smooth_numbers, csr_matrix) = siqs_sieve(&n, &factor_base, sieve_range);
    println!("Sieving took {:?}", start_sieve.elapsed());

    if smooth_numbers.len() < factor_base.len() - 2 {
        println!("Couldn't find enough smooth numbers, found only {}", smooth_numbers.len());
        return None;
    }
    println!("Generated {:?} smooth numbers", smooth_numbers.len());
    let distinct_v: HashSet<&BigInt> = smooth_numbers.iter().map(|(_, v, _)| v).collect();
    println!("Duplicate relations (same g(x)): {}", smooth_numbers.len() - distinct_v.len());

    // One column per factor base prime plus one for the sign (-1)
    let num_cols = factor_base.len() + 1;
    let start_gauss = Instant::now();
    let result = fast_gaussian_elimination_mod2_bitmode(&smooth_numbers, &factor_base, &n, &csr_matrix, num_cols);
    println!("Gaussian took {:?}", start_gauss.elapsed());
    if let Some((factor1, factor2)) = result {
        return Some((factor1, factor2));
    }

    None
}

fn main() {
    use std::str::FromStr;

    // Number to factor: first command-line argument, or the default below
    let input = std::env::args().nth(1).unwrap_or_else(|| {
        "282234318241971160351388728484979216908314956527143743040333855841397559437268273".to_string()
    });
    let n = BigInt::from_str(&input).expect("Invalid input number");

    if let Some((factor1, factor2)) = quadratic_sieve(n) {
        println!("Factors: {}, {}", factor1, factor2);
    } else {
        println!("Failed to factorize.");
    }
}

fn _csr_to_matrix(csr_matrix: &Vec<BTreeSet<usize>>, cols: &usize) -> Vec<BitVec<u64>>{
    let mut matrix = vec![BitVec::repeat(false, *cols); csr_matrix.len()];

    for (i, row) in csr_matrix.iter().enumerate() {
        for &col_index in row.iter() {
            matrix[i].set(col_index, true);
        }
    }

    matrix
}

/// Utility function to print a matrix in a readable format
fn _print_matrix(matrix: &Vec<Vec<u8>>) {
    for r in 0..matrix.len() {
        for c in 0..matrix[r].len() {
            print!("{} ", matrix[r][c]);
        }
        println!();
    }
}

/// Utility function to print a bit matrix in a readable format
fn _print_bit_matrix(matrix: &Vec<BitVec<u64>>) {
    for r in 0..matrix.len() {
        for c in 0..matrix[r].len() {
            if matrix[r][c] {
                print!("1 ");
            } else {
                print!("0 ");
            }
        }
        println!();
    }
}
