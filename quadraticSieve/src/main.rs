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
            // A prime dividing n (here: dividing the multiplier k of kn)
            // divides g(x) at one root instead of two, but still belongs in
            // the factor base
            if is_quadratic_residue(n, candidate) || mod_i64(n, candidate) == 0 {
                factor_base.push(candidate);
            }
        }
        candidate += 2; // Skip even numbers
    }
    factor_base
}

fn is_quadratic_residue(n: &BigInt, p: i64) -> bool {
    // Euler's criterion: n^((p-1)/2) = 1 (mod p). Reduce n mod p first so the
    // exponentiation runs on machine integers, not BigInts (the factor base
    // and the multiplier choice call this tens of thousands of times).
    let r = mod_i64(n, p);
    r != 0 && mod_exp(r, (p - 1) / 2, p) == 1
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

/// Inverse of a mod p for 0 < a < p and gcd(a, p) = 1, by the extended
/// Euclidean algorithm on u32 (cheaper than a^(p-2) mod p).
fn inverse_mod_u32(a: u32, p: u32) -> u32 {
    let (mut r0, mut r1) = (p as i64, a as i64);
    let (mut t0, mut t1) = (0i64, 1i64);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    debug_assert_eq!(r0, 1, "{} has no inverse mod {}", a, p);
    t0.rem_euclid(p as i64) as u32
}

/// Compute n mod p in [0, p), also for negative n.
///
/// For p below 2^32 (every factor base prime) this runs over n's 32-bit
/// digits with native u64 arithmetic, (r * 2^32 + digit) mod p, instead of a
/// BigInt division that allocates; starting a new SIQS polynomial family
/// does this a few times per factor base prime.
fn mod_i64(n: &num_bigint::BigInt, p: i64) -> i64 {
    if p > 0 && p <= u32::MAX as i64 {
        let p = p as u64;
        let mut r = 0u64;
        for d in n.magnitude().iter_u32_digits().rev() {
            r = ((r << 32) | d as u64) % p;
        }
        let r = r as i64;
        return if n.is_negative() && r != 0 { p as i64 - r } else { r };
    }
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

/// Sieve parameters by size of n: (digits, factor base size, sieve half-width
/// M, large prime multiplier). The factor base size is interpolated linearly
/// between rows on the exact size of n (in fractional digits); M and the
/// multiplier come from the row at or below n, since M should stay a multiple
/// of 65536. "Digits" here is log10(n), so a 70-digit n is at about 69.5.
/// The rows at 69, 74 and 79 were tuned by sweeps (bench/sweep.csv); the
/// optimum is flat, e.g. 15k-20k primes are within 2% of each other at 70 digits.
/// With block sieving, M = 4 * 65536 is slightly better than 3 * 65536 there.
const SIQS_PARAMETERS: &[(f64, usize, i64, u64)] = &[
    (30.0, 200, 65536, 64),
    (35.0, 300, 65536, 64),
    (37.0, 400, 65536, 64),
    (39.0, 500, 65536, 64),
    (41.0, 600, 65536, 64),
    (43.0, 700, 65536, 64),
    (45.0, 1000, 65536, 64),
    (49.0, 1200, 65536, 64),
    (53.0, 2000, 65536 * 3, 64),
    (57.0, 4000, 65536 * 3, 64),
    (61.0, 6000, 65536 * 3, 64),
    (69.0, 15000, 65536 * 4, 64),
    (74.0, 22000, 65536 * 4, 64),
    (79.0, 40000, 65536 * 4, 64),
    (88.0, 55000, 65536 * 4, 64),
    (94.0, 60000, 65536 * 9, 64),
    (100.0, 100000, 65536 * 9, 64),
];

/// Factor base size, sieve half-width M and large prime multiplier for n
fn siqs_choose_parameters(n: &BigInt) -> (usize, i64, u64) {
    let digits = n.bits() as f64 * std::f64::consts::LOG10_2;
    let table = SIQS_PARAMETERS;
    let i = table.iter().rposition(|row| row.0 <= digits).unwrap_or(0);
    let (d0, fb0, m, lp) = table[i];
    let fb = match table.get(i + 1) {
        Some(&(d1, fb1, _, _)) if digits > d0 => {
            let t = (digits - d0) / (d1 - d0);
            (fb0 as f64 + t * (fb1 as f64 - fb0 as f64)).round() as usize
        }
        _ => fb0,
    };
    (fb, m, lp)
}

/// Check if number can be factored with primes from factor base
/// If so, return the exponent vector and the indices of odd exponents.
///
/// The sign is treated as an extra "prime" -1 stored at index
/// `factor_base.len()` (one past the last prime), so negative values of
/// g(x) are valid relations instead of being discarded.
///
/// `n` must be g(x) for the current polynomial, x = j - range for array index
/// j, and `roots` its sieve roots. A prime p divides g(x) exactly when
/// x = root1 or root2 (mod p), that is when j mod p is the root's first
/// position in the array, or when p divides a (then p | b^2 - n, so p
/// divides every g(x)). Only those primes are divided out, so the BigInt work
/// is proportional to the number of prime factors, not to the size of the
/// factor base. j mod p uses `reciprocals` (see fastmod_u32), not a division.
///
/// Also returns the cofactor left after dividing out the factor base: 1 for a
/// full relation, or a single large prime for a partial one. Cofactors above
/// `large_prime_bound` are rejected. The bound is below p_max^2, so such a
/// cofactor is always prime: any prime factor of g(x) up to p_max is in the
/// factor base (n is a square mod it), so the cofactor has no factor below p_max.
fn siqs_trial_division(mut n: BigInt, factor_base: &[i64], roots: &SieveRoots, j: u32, range_mod: &[u32], reciprocals: &[u64], large_prime_bound: u64) -> Option<(Exponents, BTreeSet<usize>, u64)> {

    let sign_index = factor_base.len();
    let mut factor_exponents: Exponents = Vec::new();
    let mut factor_indices: BTreeSet<usize> = BTreeSet::new();

    // The sign has the largest index, so it goes last to keep the list sorted
    let negative = n.is_negative();
    if negative {
        n = -n;
        factor_indices.insert(sign_index);
    }
    let finish = |mut exponents: Exponents| {
        if negative {
            exponents.push((sign_index as u32, 1));
        }
        exponents
    };

    for (i, &p) in factor_base.iter().enumerate() {
        let r1 = roots.root1[i];
        let divides = if r1 == NO_ROOT {
            true
        } else {
            let pu = p as u32;
            let j_mod_p = if j < pu { j } else { fastmod_u32(j, reciprocals[i], pu) };
            // Position of root r in the array, mod p: (r + range) mod p
            let position = |r: u32| { let s = r + range_mod[i]; if s >= pu { s - pu } else { s } };
            j_mod_p == position(r1) || j_mod_p == position(roots.root2[i])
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
        debug_assert!(exp > 0, "root test said {} divides g(x) at index {}", p, j);
        factor_exponents.push((i as u32, exp));
        if exp % 2 != 0 {
            factor_indices.insert(i);
        }

        if n.is_one() {
            return Some((finish(factor_exponents), factor_indices, 1));
        }
    }

    match n.to_u64() {
        Some(cofactor) if cofactor <= large_prime_bound => Some((finish(factor_exponents), factor_indices, cofactor)),
        _ => None,
    }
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
            // The factor base is sorted: find where ideal would go, then take
            // the nearest unused prime below or above it
            let at = 1 + factor_base[1..=last].partition_point(|&p| (p as f64) < ideal);
            let below = (1..at).rev().find(|i| !q.contains(i));
            let above = (at..=last).find(|i| !q.contains(i));
            let distance = |i: usize| (factor_base[i] as f64 / ideal).ln().abs();
            let pick = match (below, above) {
                (Some(b), Some(a)) => Some(if distance(b) <= distance(a) { b } else { a }),
                (b, a) => b.or(a),
            };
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
        let ainv = inverse_mod_u32(a_mod_p as u32, p as u32) as u64;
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

/// Exponents of a relation's factorisation, as (factor base index, exponent)
/// pairs sorted by index, nonzero exponents only. The sign is index
/// factor_base.len(). A relation has only ~20 of them, so this is far smaller
/// than one byte per factor base prime (30 KB per relation at 75 digits).
type Exponents = Vec<(u32, u8)>;

/// Sum of two sorted sparse exponent lists (the product of the two values)
fn add_exponents(a: &Exponents, b: &Exponents) -> Exponents {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
            out.push(a[i]);
            i += 1;
        } else if i == a.len() || b[j].0 < a[i].0 {
            out.push(b[j]);
            j += 1;
        } else {
            out.push((a[i].0, a[i].1 + b[j].1));
            i += 1;
            j += 1;
        }
    }
    out
}

/// a mod d for 32-bit a and d >= 2, given m = u64::MAX / d + 1: two
/// multiplications instead of a division (Lemire, Kaser and Kurz, "Faster
/// remainder by direct computation", 2019; exact for all 32-bit a and d).
#[inline]
fn fastmod_u32(a: u32, m: u64, d: u32) -> u32 {
    let low = m.wrapping_mul(a as u64);
    ((low as u128 * d as u128) >> 64) as u32
}

/// Marks a factor base prime that divides a, and is therefore not sieved
const NO_ROOT: u32 = u32::MAX;

/// Block size for sieving small primes: the L1 data cache size
const SIEVE_BLOCK: usize = 32 * 1024;

/// Where the sieving time goes, summed over all polynomials
#[derive(Default)]
struct SieveProfile {
    polys: u64,
    candidates: u64,
    poly_time: std::time::Duration,
    /// Part of poly_time spent starting a new a (siqs_first_poly)
    first_poly_time: std::time::Duration,
    sieve_time: std::time::Duration,
    scan_time: std::time::Duration,
    check_time: std::time::Duration,
}

/// Adds the time until it is dropped to a duration (also on `continue`)
struct AddElapsed<'a>(&'a mut std::time::Duration, Instant);

impl Drop for AddElapsed<'_> {
    fn drop(&mut self) {
        *self.0 += self.1.elapsed();
    }
}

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
    primes: &[u32],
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

    let SieveRoots { root1, root2, bainv } = roots;
    update_roots(root1, root2, &bainv[v - 1], primes, z_positive);

    siqs_make_polys(n, &g.a, &b)
}

/// Use AVX2 for the root updates when the CPU has it (cleared by --no-simd)
static USE_SIMD: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// Moves every sieve root by -d (z_positive: b grew) or +d mod p, leaving
/// NO_ROOT entries alone. Uses the AVX2 build of the same code when the CPU
/// supports it, decided at run time, so the binary still runs on CPUs (or
/// architectures) without AVX2.
fn update_roots(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
    #[cfg(target_arch = "x86_64")]
    {
        if USE_SIMD.load(std::sync::atomic::Ordering::Relaxed) && std::is_x86_feature_detected!("avx2") {
            // Safe: the CPU supports AVX2, checked just above
            unsafe { update_roots_avx2(root1, root2, delta, primes, z_positive) };
            return;
        }
    }
    update_roots_kernel(root1, root2, delta, primes, z_positive);
}

/// The kernel compiled with AVX2 enabled; the compiler vectorises it to
/// eight roots per instruction. Only call it on a CPU with AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn update_roots_avx2(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
    update_roots_kernel(root1, root2, delta, primes, z_positive);
}

/// Branchless root update, written so the compiler can vectorise it.
/// Moving by +d is the same as moving by -(p - d), so both directions
/// compute t = r - e with e in 1..=p, then add p back when t went negative
/// (all values are below 2^31, so the sign bit is a borrow flag).
#[inline(always)]
fn update_roots_kernel(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
    #[inline(always)]
    fn step(r: u32, e: u32, p: u32) -> u32 {
        let t = r.wrapping_sub(e) as i32;
        let moved = t.wrapping_add((t >> 31) & p as i32) as u32;
        if r == NO_ROOT { r } else { moved }
    }
    let len = primes.len();
    let (root1, root2, delta) = (&mut root1[..len], &mut root2[..len], &delta[..len]);
    if z_positive {
        for k in 0..len {
            let (d, p) = (delta[k], primes[k]);
            root1[k] = step(root1[k], d, p);
            root2[k] = step(root2[k], d, p);
        }
    } else {
        for k in 0..len {
            let p = primes[k];
            let e = p - delta[k];
            root1[k] = step(root1[k], e, p);
            root2[k] = step(root2[k], e, p);
        }
    }
}

/// Read-only data shared by all sieving threads
struct SieveShared<'a> {
    n: &'a BigInt,
    factor_base: &'a Vec<i64>,
    mod_squares: Vec<Vec<i64>>,
    /// Rounded log2 of each factor base prime
    logs: Vec<u8>,
    /// Sieve value at which a position becomes a candidate
    limit: u8,
    range: i64,
    large_prime_bound: u64,
    /// Factor base indices first_sieved..small_end are block sieved
    first_sieved: usize,
    small_end: usize,
    /// range mod p for each prime, so a root's first position in the array
    /// is found without a division
    range_mod: Vec<u32>,
    /// u64::MAX / p + 1 for each prime, for fastmod_u32
    reciprocals: Vec<u64>,
    /// The factor base as u32, for the root updates
    primes: Vec<u32>,
}

/// A relation found by a sieving thread: u, v = g(x) with u^2 = v (mod n),
/// v's exponents and odd-exponent indices, and its large prime (1 if none)
type FoundRelation = (BigInt, BigInt, Exponents, BTreeSet<usize>, u64);

/// One sieving thread. Works through its own polynomial families (each
/// thread picks its own random a) and sends every relation it finds, full or
/// partial, to the collecting thread. Stops when `done` is set or the
/// receiver is gone.
fn siqs_worker(shared: &SieveShared, done: &std::sync::atomic::AtomicBool, tx: std::sync::mpsc::Sender<FoundRelation>) -> SieveProfile {
    use std::sync::atomic::Ordering;
    let SieveShared { n, factor_base, range, limit, first_sieved, small_end, .. } = *shared;
    let logs = &shared.logs;

    // Reused for every polynomial instead of being reallocated
    let mut sieve_arr: Vec<u8> = vec![0; 2 * range as usize + 1];
    let mut next_hit: Vec<[usize; 2]> = vec![[usize::MAX; 2]; small_end];
    let range_mod = &shared.range_mod;

    let mut poly_num = 0;
    let mut g = Poly { coefficients: Vec::new(), a: BigInt::zero(), b: BigInt::zero() };
    let mut h = Poly { coefficients: Vec::new(), a: BigInt::zero(), b: BigInt::zero() };
    let mut b_arr = Vec::new();
    let mut roots = SieveRoots { root1: Vec::new(), root2: Vec::new(), bainv: Vec::new() };
    let mut profile = SieveProfile::default();

    'polys: while !done.load(Ordering::Relaxed) {
        let t = Instant::now();
        if poly_num == 0 {
            (g, h, b_arr, roots) = siqs_first_poly(n, range, factor_base, &shared.mod_squares);
            profile.first_poly_time += t.elapsed();
        } else {
            (g, h) = siqs_next_poly(n, &shared.primes, poly_num, g, &b_arr, &mut roots);
        }
        poly_num += 1;

        // An a with s primes gives 2^(s-1) distinct polynomials: the first one
        // plus siqs_next_poly for i = 1 .. 2^(s-1) - 1. Going one further
        // flips the sign of B_s, which mirrors an earlier polynomial (b -> -b)
        // and only repeats its relations.
        if poly_num >= 2i32.pow(b_arr.len() as u32 - 1) {
            poly_num = 0;
        }
        profile.polys += 1;
        profile.poly_time += t.elapsed();

        let t = Instant::now();
        sieve_arr.fill(0);
        let len = sieve_arr.len();

        // Index j in the array is x = j - range, so root r (x = r mod p) first
        // appears at j = (r + range) mod p. Both terms are below p.
        let first_hit = |i: usize, r: u32| {
            let p = factor_base[i] as u32;
            let j = r + range_mod[i];
            (if j >= p { j - p } else { j }) as usize
        };

        // Primes below SIEVE_BLOCK hit every block of the array many times.
        // Sieve them one cache-sized block at a time, so each block is loaded
        // into L1 once instead of once per prime, keeping each root's next
        // position between blocks.
        for i in first_sieved..small_end {
            next_hit[i] = if roots.root1[i] == NO_ROOT {
                [usize::MAX; 2]
            } else {
                // A prime dividing the multiplier has a single root (t = 0)
                let second = if roots.root2[i] == roots.root1[i] { usize::MAX } else { first_hit(i, roots.root2[i]) };
                [first_hit(i, roots.root1[i]), second]
            };
        }
        for block_end in (SIEVE_BLOCK..len + SIEVE_BLOCK).step_by(SIEVE_BLOCK) {
            let block_end = block_end.min(len);
            for i in first_sieved..small_end {
                let p = factor_base[i] as usize;
                let logp = logs[i];
                for k in 0..2 {
                    let mut j = next_hit[i][k];
                    while j < block_end {
                        let cell = &mut sieve_arr[j];
                        *cell = cell.saturating_add(logp);
                        j += p;
                    }
                    next_hit[i][k] = j;
                }
            }
        }

        // Larger primes hit a block at most a couple of times: one pass each.
        // (A bucket sieve, filing these hits per block and applying them while
        // the block is in L1, was 8% faster on one thread but 10-15% slower
        // with four, from the extra memory traffic, so it is not used.)
        for i in small_end..factor_base.len() {
            if roots.root1[i] == NO_ROOT {
                continue;
            }
            let p = factor_base[i] as usize;
            let logp = logs[i];
            for r in [roots.root1[i], roots.root2[i]] {
                for j in (first_hit(i, r)..len).step_by(p) {
                    let cell = &mut sieve_arr[j];
                    *cell = cell.saturating_add(logp);
                }
            }
        }
        profile.sieve_time += t.elapsed();

        let t_scan = Instant::now();
        // Candidates are rare, so test 64 cells at a time with a maximum (which
        // the compiler vectorises) and only look inside blocks that have one
        for (block, cells) in sieve_arr.chunks(64).enumerate() {
            if cells.iter().fold(0u8, |m, &v| m.max(v)) < limit {
                continue;
            }
            for (k, &val) in cells.iter().enumerate() {
                if val < limit {
                    continue;
                }
                profile.candidates += 1;
                let _timer = AddElapsed(&mut profile.check_time, Instant::now());
                let j = block * 64 + k;
                let x = j as i64 - range;
                let gx = eval_poly(&g.coefficients, x);
                if let Some((exponents, indices, cofactor)) = siqs_trial_division(gx.clone(), factor_base, &roots, j as u32, range_mod, &shared.reciprocals, shared.large_prime_bound) {
                    let u = eval_poly(&h.coefficients, x);
                    // v = g(x) may be negative, so compare canonical residues
                    assert!((&u * &u).mod_floor(n) == gx.mod_floor(n));
                    if tx.send((u, gx, exponents, indices, cofactor)).is_err() {
                        break 'polys;
                    }
                }
            }
        }
        profile.scan_time += t_scan.elapsed();
    }
    profile
}

/// Main sieving function for SIQS
/// `lp_multiplier`: large primes up to this multiple of the largest factor
/// base prime are kept in partial relations; 1 turns that off.
/// `threads` sieving threads run independent polynomial families; this
/// thread collects their relations, combines partials and stops them.
/// `slack`: how many bits below log2(M sqrt(n)) a sieve value may be and
/// still be checked (default: 27 + log2(lp_multiplier); tuned at 70-75 digits).
fn siqs_sieve(n: &BigInt, factor_base: &Vec<i64>, range: i64, lp_multiplier: u64, threads: usize, slack: Option<u64>) -> (Vec<(BigInt, BigInt, Exponents)>, Vec<BTreeSet<usize>>) {
    let setup_start = Instant::now();

    let mut expected_relations = factor_base.len() + 100;
    while expected_relations % 256 != 0 {
        expected_relations += 1;
    }

    let mod_squares: Vec<Vec<i64>> = factor_base.iter().map(|&p| modular_sqrt(n, p)).collect();

    // The sieve array holds sums of rounded log2(p), not the values g(x)
    // themselves. Those sums are bounded by about log2(M * sqrt(n)), roughly
    // 150 for an 80-digit n, so a u8 is enough (saturating on overflow).
    let logs: Vec<u8> = factor_base.iter().map(|&p| (p as f64).log2().round() as u8).collect();

    // Large prime variation: also keep relations that are smooth apart from one
    // prime L <= large_prime_bound ("partials"). Two partials with the same L
    // multiply to a full relation, since L^2 is a square.
    let p_max = *factor_base.last().unwrap() as u64;
    let large_prime_bound = (p_max * lp_multiplier).min(p_max * p_max - 1);

    // A position is a candidate when its log sum reaches this threshold.
    // It depends only on n and the interval, so compute it once. The slack
    // covers the unsieved small primes and rounding, plus room for a large
    // prime.
    let slack = slack.unwrap_or(27 + (lp_multiplier as f64).log2().round() as u64);
    let limit: u8 = ((range * n.sqrt()).bits() - 1 - slack).min(u8::MAX as u64) as u8;

    // Primes up to 20 are not sieved (they contribute little and cost the
    // most). Factor base indices first_sieved..small_end are below
    // SIEVE_BLOCK and are block sieved.
    let first_sieved = factor_base.partition_point(|&p| p <= 20);
    let small_end = factor_base.partition_point(|&p| (p as usize) < SIEVE_BLOCK).max(first_sieved);

    let range_mod: Vec<u32> = factor_base.iter().map(|&p| (range % p) as u32).collect();
    let reciprocals: Vec<u64> = factor_base.iter().map(|&p| u64::MAX / p as u64 + 1).collect();
    let primes: Vec<u32> = factor_base.iter().map(|&p| p as u32).collect();
    let shared = SieveShared { n, factor_base, mod_squares, logs, limit, range, large_prime_bound, first_sieved, small_end, range_mod, reciprocals, primes };

    let mut smooth_numbers = Vec::new();
    let mut csr_matrix: Vec<BTreeSet<usize>> = Vec::new();
    let mut seen_v: HashSet<BigInt> = HashSet::new();
    // First partial relation seen for each large prime
    let mut partials: std::collections::HashMap<u64, (BigInt, BigInt, Exponents)> = std::collections::HashMap::new();
    let (mut full_count, mut combined_count) = (0, 0);
    let mut profile = SieveProfile::default();
    println!("Sieve profile: setup {:?}", setup_start.elapsed());
    let loop_start = Instant::now();

    let done = std::sync::atomic::AtomicBool::new(false);
    std::thread::scope(|scope| {
        let (tx, rx) = std::sync::mpsc::channel::<FoundRelation>();
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let tx = tx.clone();
                let (shared, done) = (&shared, &done);
                scope.spawn(move || siqs_worker(shared, done, tx))
            })
            .collect();
        drop(tx);

        for (u, v, exponents, indices, cofactor) in rx.iter() {
            // The same relation can come up again if an a is reused (also by
            // two threads); a duplicate only produces a trivial dependency
            if !seen_v.insert(v.clone()) {
                continue;
            }

            let (u, v, exponents, indices) = if cofactor == 1 {
                full_count += 1;
                (u, v, exponents, indices)
            } else {
                match partials.entry(cofactor) {
                    std::collections::hash_map::Entry::Vacant(e) => {
                        e.insert((u, v, exponents));
                        continue;
                    }
                    std::collections::hash_map::Entry::Occupied(e) => {
                        // u1^2 = s1 L and u2^2 = s2 L (mod n), so
                        // (u1 u2 / L)^2 = s1 s2 (mod n), which is smooth
                        let (u1, v1, e1) = e.get();
                        let l = BigInt::from(cofactor);
                        let u = (u1 * &u * inv_mod(&l, n)).mod_floor(n);
                        let v = (v1 / &l) * (&v / &l);
                        assert!((&u * &u).mod_floor(n) == v.mod_floor(n));
                        let exponents = add_exponents(e1, &exponents);
                        let indices: BTreeSet<usize> = exponents.iter().filter(|&&(_, e)| e % 2 == 1).map(|&(i, _)| i as usize).collect();
                        combined_count += 1;
                        (u, v, exponents, indices)
                    }
                }
            };

            if smooth_numbers.len() % 100 == 0 {
                println!("Smooth relations {} ({} full, {} from {} large primes)",
                    smooth_numbers.len(), full_count, combined_count, partials.len());
            }

            smooth_numbers.push((u, v, exponents));
            csr_matrix.push(indices);
            if smooth_numbers.len() >= expected_relations {
                done.store(true, std::sync::atomic::Ordering::Relaxed);
                break;
            }
        }
        // Dropping the receiver also makes any worker blocked on send return
        drop(rx);

        for worker in workers {
            let p = worker.join().expect("sieving thread panicked");
            profile.polys += p.polys;
            profile.candidates += p.candidates;
            profile.poly_time += p.poly_time;
            profile.first_poly_time += p.first_poly_time;
            profile.sieve_time += p.sieve_time;
            profile.scan_time += p.scan_time;
            profile.check_time += p.check_time;
        }
    });

    println!("Sieve profile: polynomial loop {:?} on {} threads", loop_start.elapsed(), threads);
    println!("Sieve profile: {} polynomials, {} candidates, {} full + {} combined relations, {} partials",
        profile.polys, profile.candidates, full_count, combined_count, partials.len());
    println!("Sieve profile (summed over threads): polynomials {:?} (new a: {:?}), sieving {:?}, scanning {:?} of which checking candidates {:?}",
        profile.poly_time, profile.first_poly_time, profile.sieve_time, profile.scan_time, profile.check_time);

    (smooth_numbers, csr_matrix)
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

/// Finds dependencies of a GF(2) matrix: sets of rows that sum to zero.
/// Gaussian elimination after Koç and Arachchige,
/// "A fast algorithm for Gaussian elimination over GF(2)":
/// https://www.cs.umd.edu/~gasarch/TOPICS/factoring/fastgauss.pdf
///
/// `rows[r]` lists the columns (in `0..num_cols`) set in row r. The matrix is
/// stored transposed, one bit row per column with one bit per row, packed
/// into u64 words.
///
/// For each column, its first set row becomes the pivot and the column is
/// added to every other column that has that row set. Each row that never
/// becomes a pivot (a "free" row) then gives a dependency: itself plus the
/// pivot row of every column in which it is set.
fn gf2_dependencies(rows: &[Vec<usize>], num_cols: usize) -> Vec<Vec<usize>> {
    let num_rows = rows.len();
    let words = (num_rows + 63) / 64;

    let mut transpose: Vec<Vec<u64>> = vec![vec![0u64; words]; num_cols];
    for (r, row) in rows.iter().enumerate() {
        for &col in row {
            transpose[col][r / 64] ^= 1u64 << (r % 64);
        }
    }

    let bit = |row: &[u64], r: usize| (row[r / 64] >> (r % 64)) & 1 == 1;

    // pivot[c] = row chosen as pivot for column c, if any
    let mut pivot: Vec<Option<usize>> = vec![None; num_cols];
    let mut is_pivot = vec![false; num_rows];
    let mut pivot_row = vec![0u64; words];
    for c in 0..num_cols {
        // First set bit of this column = its pivot row
        let Some(w) = transpose[c].iter().position(|&x| x != 0) else { continue };
        let r = w * 64 + transpose[c][w].trailing_zeros() as usize;
        pivot[c] = Some(r);
        is_pivot[r] = true;

        // Copy the pivot column once, then clear row r from all other columns
        pivot_row.copy_from_slice(&transpose[c]);
        for (k, col) in transpose.iter_mut().enumerate() {
            if k != c && bit(col, r) {
                xor_words(col, &pivot_row);
            }
        }
    }

    (0..num_rows)
        .filter(|&r| !is_pivot[r])
        .map(|free| {
            let mut dependency = vec![free];
            for c in 0..num_cols {
                if let Some(p) = pivot[c] {
                    if bit(&transpose[c], free) {
                        dependency.push(p);
                    }
                }
            }
            dependency
        })
        .collect()
}

/// Hasher for small integer keys: one multiplication (Fibonacci hashing)
/// instead of the default SipHash, which is built to resist hash flooding
/// and is several times slower.
#[derive(Default, Clone, Copy)]
struct IndexHasher(u64);

impl std::hash::Hasher for IndexHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0.rotate_left(8) ^ b as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        }
    }
    fn write_usize(&mut self, i: usize) {
        self.0 = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
}

type IndexSet = HashSet<usize, std::hash::BuildHasherDefault<IndexHasher>>;

/// Symmetric difference (sum over GF(2)) of two sorted index lists.
fn sym_diff(a: &[usize], b: &[usize]) -> Vec<usize> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] {
            out.push(a[i]);
            i += 1;
        } else if a[i] > b[j] {
            out.push(b[j]);
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

/// The matrix left over by structured Gaussian elimination.
struct ReducedMatrix {
    /// Columns (renumbered to `0..num_cols`) set in each remaining row.
    rows: Vec<Vec<usize>>,
    /// Original relation index of each remaining row.
    original: Vec<usize>,
    /// Row additions in the order done: (o, r) means row o += row r.
    additions: Vec<(u32, u32)>,
    num_relations: usize,
    num_cols: usize,
}

impl ReducedMatrix {
    /// Turns a dependency of the reduced rows into one of the original relations.
    ///
    /// Replays the row additions backwards: if row o is in the set after
    /// "o += r", then before it the set also contains r (toggled, since a row
    /// counted twice cancels).
    fn expand(&self, dependency: &[usize]) -> Vec<usize> {
        let mut in_set = vec![false; self.num_relations];
        for &i in dependency {
            in_set[self.original[i]] ^= true;
        }
        for &(o, r) in self.additions.iter().rev() {
            if in_set[o as usize] {
                in_set[r as usize] ^= true;
            }
        }
        (0..self.num_relations).filter(|&i| in_set[i]).collect()
    }
}

/// Structured Gaussian elimination, after Pomerance and Smith,
/// "Reduction of Huge, Sparse Matrices over Finite Fields Via Created
/// Catastrophes": https://math.dartmouth.edu/~carlp/PDF/paper86.pdf
///
/// `csr_matrix[r]` holds the columns set in relation r. Rows are relations and
/// a dependency is a set of rows summing to zero. The columns are split into
/// active and inactive ones; all columns start active. The steps are:
///
/// 1. A column of weight 0 is dropped (it doesn't constrain anything).
/// 2. An active column of weight 1 can't be cancelled, so its only row can't
///    be in any dependency: delete that row.
/// 3. If there are more than `excess` rows beyond the number of nonzero
///    columns (active and inactive), delete the heaviest rows.
/// 4. A row with exactly one active column c is added to every other row that
///    has c set. Column c then has weight 1 and step 2 deletes the row.
/// 5. When no row qualifies for step 4, declare the heaviest active columns
///    inactive (the "created catastrophe"), which brings more rows down to one
///    active column.
///
/// When no active column has weight left, every remaining row lives in the
/// inactive columns only. That is a much smaller matrix, solved densely. Each
/// remaining row keeps track of which original relations were added into it,
/// so its dependencies can be mapped back to the relations.
///
/// Every step keeps (rows − nonzero columns) the same or, in step 3, lowers it
/// to `excess`, so the reduced matrix still has at least `excess` dependencies.
fn structured_gaussian_elimination(csr_matrix: &[BTreeSet<usize>], num_cols: usize, excess: usize) -> ReducedMatrix {
    let num_rows = csr_matrix.len();
    let mut rows: Vec<Vec<usize>> = csr_matrix.iter().map(|r| r.iter().copied().collect()).collect();
    let mut additions: Vec<(u32, u32)> = Vec::new();
    let mut alive = vec![true; num_rows];
    let mut live_rows = num_rows;

    // Weight of every column. Only active columns also keep the set of their
    // rows: inactive ones are never pivoted on, so their weight is enough, and
    // fill-in there costs a counter update instead of a hash set update.
    let mut active = vec![true; num_cols];
    let mut col_weight = vec![0u32; num_cols];
    let mut cols: Vec<IndexSet> = vec![IndexSet::default(); num_cols];
    for (r, row) in rows.iter().enumerate() {
        for &c in row {
            cols[c].insert(r);
            col_weight[c] += 1;
        }
    }
    let mut live_cols = col_weight.iter().filter(|&&w| w > 0).count();
    // Number of active columns set in each row
    let mut active_weight: Vec<u32> = rows.iter().map(|r| r.len() as u32).collect();

    // Active columns that may have dropped to weight 1, rows that may have
    // dropped to one active column
    let mut col_work: Vec<usize> = (0..num_cols).collect();
    let mut row_work: Vec<usize> = (0..num_rows).collect();

    macro_rules! delete_row {
        ($r:expr) => {{
            let r = $r;
            alive[r] = false;
            live_rows -= 1;
            for &c in &rows[r] {
                col_weight[c] -= 1;
                if col_weight[c] == 0 {
                    live_cols -= 1;
                }
                if active[c] {
                    cols[c].remove(&r);
                    col_work.push(c);
                }
            }
            rows[r] = Vec::new();
        }};
    }

    let mut catastrophes = 0;
    loop {
        loop {
            // Step 2: delete the row of each active column of weight 1
            if let Some(c) = col_work.pop() {
                if active[c] && cols[c].len() == 1 {
                    let r = *cols[c].iter().next().unwrap();
                    delete_row!(r);
                }
                continue;
            }

            // Step 4: eliminate the active column of a row with only one
            if let Some(r) = row_work.pop() {
                if !alive[r] || active_weight[r] != 1 {
                    continue;
                }
                let c = *rows[r].iter().find(|&&c| active[c]).unwrap();

                let pivot_row = std::mem::take(&mut rows[r]);
                let others: Vec<usize> = cols[c].iter().copied().filter(|&o| o != r).collect();
                for o in others {
                    // rows[o] += pivot_row, as a merge of two sorted lists,
                    // updating column weights and sets on the way
                    let old = std::mem::take(&mut rows[o]);
                    let mut merged = Vec::with_capacity(old.len() + pivot_row.len());
                    let (mut i, mut j) = (0, 0);
                    while i < old.len() || j < pivot_row.len() {
                        if j == pivot_row.len() || (i < old.len() && old[i] < pivot_row[j]) {
                            merged.push(old[i]);
                            i += 1;
                        } else if i == old.len() || pivot_row[j] < old[i] {
                            // Column k is new in row o
                            let k = pivot_row[j];
                            merged.push(k);
                            col_weight[k] += 1;
                            if col_weight[k] == 1 {
                                live_cols += 1;
                            }
                            if active[k] {
                                cols[k].insert(o);
                                active_weight[o] += 1;
                            }
                            j += 1;
                        } else {
                            // Column k cancels out of row o
                            let k = old[i];
                            col_weight[k] -= 1;
                            if col_weight[k] == 0 {
                                live_cols -= 1;
                            }
                            if active[k] {
                                cols[k].remove(&o);
                                active_weight[o] -= 1;
                                col_work.push(k);
                            }
                            i += 1;
                            j += 1;
                        }
                    }
                    rows[o] = merged;
                    additions.push((o as u32, r as u32));
                    if active_weight[o] == 1 {
                        row_work.push(o);
                    }
                }
                // Column c is now set in row r only
                rows[r] = pivot_row;
                delete_row!(r);
                continue;
            }

            break;
        }

        // Step 3: delete the heaviest rows beyond the excess we want to keep
        if live_rows > live_cols + excess {
            let mut by_weight: Vec<usize> = (0..num_rows).filter(|&r| alive[r]).collect();
            by_weight.sort_by_key(|&r| std::cmp::Reverse(rows[r].len()));
            let count = live_rows - live_cols - excess;
            for &r in by_weight.iter().take(count) {
                delete_row!(r);
            }
            continue;
        }

        // Step 5: make the heaviest active columns inactive
        let mut heavy: Vec<usize> = (0..num_cols).filter(|&c| active[c] && col_weight[c] > 0).collect();
        if heavy.is_empty() {
            break;
        }
        let count = heavy.len() / 200 + 1;
        if count < heavy.len() {
            heavy.select_nth_unstable_by_key(count - 1, |&c| std::cmp::Reverse(col_weight[c]));
            heavy.truncate(count);
        }
        catastrophes += 1;
        for c in heavy {
            active[c] = false;
            for &r in cols[c].iter() {
                active_weight[r] -= 1;
                if active_weight[r] == 1 {
                    row_work.push(r);
                }
            }
            cols[c] = IndexSet::default();
        }
    }
    println!("Structured elimination made {} catastrophes", catastrophes);

    // What's left: live rows, set only in inactive columns. Renumber those.
    let mut new_index = vec![usize::MAX; num_cols];
    let mut reduced_cols = 0;
    for c in 0..num_cols {
        if col_weight[c] > 0 {
            debug_assert!(!active[c], "an active column survived the reduction");
            new_index[c] = reduced_cols;
            reduced_cols += 1;
        }
    }
    debug_assert_eq!(reduced_cols, live_cols);
    let mut reduced = ReducedMatrix { rows: Vec::new(), original: Vec::new(), additions, num_relations: num_rows, num_cols: reduced_cols };
    for r in (0..num_rows).filter(|&r| alive[r]) {
        reduced.rows.push(rows[r].iter().map(|&c| new_index[c]).collect());
        reduced.original.push(r);
    }
    reduced
}

/// Given a dependency (indices of relations u_i^2 = v_i (mod n) whose exponent
/// vectors sum to all-even), compute x = prod u_i and y = sqrt(prod v_i), both
/// mod n, and try gcd(x +- y, n).
fn find_factors_from_dependencies(
    smooth_numbers: &[(BigInt, BigInt, Exponents)],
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
        for &(j, exponent) in exponent_vector.iter() {
            product[j as usize] += exponent as u32;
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

/// Command-line options. The parameter overrides are for tuning experiments.
#[derive(Default)]
struct Options {
    /// Shrink the matrix by structured Gaussian elimination first
    reduce: bool,
    factor_base_size: Option<usize>,
    sieve_range: Option<i64>,
    lp_multiplier: Option<u64>,
    /// Sieving threads (default: all logical CPUs)
    threads: Option<usize>,
    /// Knuth-Schroeppel multiplier (default: chosen automatically; 1 = none)
    multiplier: Option<u64>,
    /// Sieve threshold slack in bits (default: 27 + log2 of the large prime multiplier)
    slack: Option<u64>,
}

/// Knuth-Schroeppel multiplier: the small squarefree k for which sieving kn
/// instead of n is expected to give the most smooth values.
///
/// For each k it scores the average log contribution of small primes to
/// g(x) = (ax+b)^2 - kn, minus the cost of kn being k times larger
/// (values grow by sqrt(k)): an odd prime p contributes 2 ln p / (p - 1) when
/// kn is a square mod p (two roots), ln p / p when p | k (one root), and 0
/// otherwise; 2 contributes 2 ln 2, ln 2 or ln 2 / 2 depending on kn mod 8.
fn choose_multiplier(n: &BigInt) -> u64 {
    const CANDIDATES: [u64; 46] = [
        1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 26, 29, 30, 31,
        33, 34, 35, 37, 38, 39, 41, 42, 43, 46, 47, 51, 53, 55, 57, 58, 59, 61,
        62, 65, 66, 67, 69, 70, 71, 73,
    ];
    let odd_primes: Vec<i64> = (3..2000i64).step_by(2).filter(|&c| is_prime(&(c as u32), None).probably()).collect();
    let ln2 = std::f64::consts::LN_2;

    let mut best = (f64::NEG_INFINITY, 1);
    for &k in CANDIDATES.iter() {
        let kn = n * k;
        let mut score = -0.5 * (k as f64).ln();
        score += match mod_i64(&kn, 8) {
            1 => 2.0 * ln2,
            5 => ln2,
            3 | 7 => 0.5 * ln2,
            _ => 0.5 * ln2, // kn even: 2 | k
        };
        for &p in &odd_primes {
            let lnp = (p as f64).ln();
            if k % p as u64 == 0 {
                score += lnp / p as f64;
            } else if is_quadratic_residue(&kn, p) {
                score += 2.0 * lnp / (p - 1) as f64;
            }
        }
        if score > best.0 {
            best = (score, k);
        }
    }
    best.1
}

/// Factors n.
fn quadratic_sieve(n: BigInt, options: &Options) -> Option<(BigInt, BigInt)> {
    let reduce = options.reduce;
    // Sieve kn for a small multiplier k; relations u^2 = v (mod kn) also hold
    // mod n, and the square root step below works mod n
    let multiplier = options.multiplier.unwrap_or_else(|| choose_multiplier(&n));
    let original_n = n;
    let n = &original_n * multiplier;
    println!("Multiplier {}", multiplier);
    let (factor_base_size, sieve_range, lp_multiplier) = siqs_choose_parameters(&n);
    let factor_base_size = options.factor_base_size.unwrap_or(factor_base_size);
    let sieve_range = options.sieve_range.unwrap_or(sieve_range);
    let lp_multiplier = options.lp_multiplier.unwrap_or(lp_multiplier);
    let threads = options.threads.unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |t| t.get()));
    println!("Factor base size {}; Sieve range {}; Large prime multiplier {}; Threads {}", factor_base_size, sieve_range, lp_multiplier, threads);

    let mut factor_base = generate_factor_base(&n, factor_base_size);

    println!("Generated factor base of length {}", factor_base.len());

    let start_sieve = Instant::now();
    // let (smooth_numbers, mut exponent_matrix, mut csr_matrix) = sieve_segment(&n, &factor_base, sieve_range);
    let (smooth_numbers, csr_matrix) = siqs_sieve(&n, &factor_base, sieve_range, lp_multiplier, threads, options.slack);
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
    let reduced = if reduce {
        let start = Instant::now();
        let reduced = structured_gaussian_elimination(&csr_matrix, num_cols, 64);
        println!("Structured elimination: {} x {} matrix reduced to {} x {} with {} row additions in {:?}",
            csr_matrix.len(), num_cols, reduced.rows.len(), reduced.num_cols, reduced.additions.len(), start.elapsed());
        Some(reduced)
    } else {
        None
    };

    let start = Instant::now();
    let dependencies = match &reduced {
        Some(reduced) => gf2_dependencies(&reduced.rows, reduced.num_cols),
        None => {
            let rows: Vec<Vec<usize>> = csr_matrix.iter().map(|r| r.iter().copied().collect()).collect();
            gf2_dependencies(&rows, num_cols)
        }
    };
    println!("Dense elimination took {:?}", start.elapsed());

    let start = Instant::now();
    let mut result = None;
    for (tried, dependency) in dependencies.iter().enumerate() {
        // Map a dependency of the reduced matrix back to the original relations
        let expanded;
        let dependency = match &reduced {
            Some(reduced) => { expanded = reduced.expand(dependency); &expanded }
            None => dependency,
        };
        if dependency.is_empty() {
            continue;
        }
        if let Some(factors) = find_factors_from_dependencies(&smooth_numbers, &factor_base, dependency, &original_n) {
            println!("Square roots took {:?}", start.elapsed());
            println!("Found a factor after trying {} of {} dependencies", tried + 1, dependencies.len());
            result = Some(factors);
            break;
        }
    }
    if result.is_none() {
        println!("Tried all {} dependencies without a factor", dependencies.len());
    }
    println!("Gaussian took {:?}", start_gauss.elapsed());

    result
}

fn main() {
    use std::str::FromStr;

    // Usage: quadraticSieve [--no-reduce] [--fb=N] [--m=N] [--lp=N] [--threads=N] [--k=N] [--slack=N] [--no-simd] [n]
    //   --no-reduce  skip structured Gaussian elimination before the dense one
    //   --fb, --m    factor base size and sieve half-width M (default: by size of n)
    //   --lp         large prime multiplier (1 turns large primes off)
    //   --threads    sieving threads (default: all logical CPUs)
    //   --k          Knuth-Schroeppel multiplier (default: chosen automatically)
    //   --slack      sieve threshold slack in bits (default: 27 + log2 of --lp)
    //   --no-simd    don't use AVX2 even if the CPU has it
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut options = Options { reduce: true, ..Default::default() };
    for arg in args.iter().filter(|a| a.starts_with("--")) {
        let (flag, value) = arg.split_once('=').unwrap_or((arg.as_str(), ""));
        match flag {
            "--no-reduce" => options.reduce = false,
            "--fb" => options.factor_base_size = Some(value.parse().expect("--fb=N")),
            "--m" => options.sieve_range = Some(value.parse().expect("--m=N")),
            "--lp" => options.lp_multiplier = Some(value.parse().expect("--lp=N")),
            "--threads" => options.threads = Some(value.parse::<usize>().expect("--threads=N").max(1)),
            "--slack" => options.slack = Some(value.parse().expect("--slack=N")),
            "--no-simd" => USE_SIMD.store(false, std::sync::atomic::Ordering::Relaxed),
            "--k" => options.multiplier = Some(value.parse::<u64>().expect("--k=N").max(1)),
            _ => panic!("unknown option {}", arg),
        }
    }
    // Number to factor: first non-flag argument, or the default below
    let input = args.iter().find(|a| !a.starts_with("--")).cloned().unwrap_or_else(|| {
        "282234318241971160351388728484979216908314956527143743040333855841397559437268273".to_string()
    });
    let n = BigInt::from_str(&input).expect("Invalid input number");

    if let Some((factor1, factor2)) = quadratic_sieve(n, &options) {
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
