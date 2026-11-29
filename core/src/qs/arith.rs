use super::*;

pub(super) fn is_quadratic_residue(n: &BigInt, p: i64) -> bool {
    // Euler's criterion: n^((p-1)/2) = 1 (mod p). Reduce n mod p first so the
    // exponentiation runs on machine integers, not BigInts (the factor base
    // and the multiplier choice call this tens of thousands of times).
    let r = mod_i64(n, p);
    r != 0 && mod_exp(r, (p - 1) / 2, p) == 1
}

/// Compute approximate natural log of a BigInt.
/// For large integers, you might convert to f64 by using log10(n) and log10(e) relations,
/// or implement a more direct approach.
pub(super) fn approximate_log(n: &BigInt) -> f64 {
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
pub(super) fn inverse_mod_u32(a: u32, p: u32) -> u32 {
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
pub(super) fn mod_i64(n: &num_bigint::BigInt, p: i64) -> i64 {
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
pub(super) fn mod_exp(base: i64, exp: i64, p: i64) -> i64 {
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
pub(super) fn eval_poly(coeff: &Vec<BigInt>, x: i64) -> BigInt {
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
pub(super) fn modular_sqrt(n: &BigInt, p: i64) -> Vec<i64> {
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

/// Computes the modular inverse of `a` modulo `m`.
/// Returns the inverse in the range [0, m-1].
/// Panics if the inverse does not exist (i.e. if gcd(a, m) != 1).
pub(super) fn inv_mod(a: &BigInt, m: &BigInt) -> BigInt {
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
pub(super) fn extended_euclid(a: &BigInt, b: &BigInt) -> (BigInt, BigInt, BigInt) {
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

/// a mod d for 32-bit a and d >= 2, given m = u64::MAX / d + 1: two
/// multiplications instead of a division (Lemire, Kaser and Kurz, "Faster
/// remainder by direct computation", 2019; exact for all 32-bit a and d).
#[inline]
pub(super) fn fastmod_u32(a: u32, m: u64, d: u32) -> u32 {
    let low = m.wrapping_mul(a as u64);
    ((low as u128 * d as u128) >> 64) as u32
}
