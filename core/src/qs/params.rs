use super::*;

pub(super) fn generate_factor_base(n: &BigInt, num_primes: usize) -> Vec<i64> {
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

/// Sieve parameters by size of n: (digits, factor base size, sieve half-width
/// M, large prime multiplier). The factor base size is interpolated linearly
/// between rows on the exact size of n (in fractional digits); M and the
/// multiplier come from the row at or below n, since M should stay a multiple
/// of 65536. "Digits" here is log10(n), so a 70-digit n is at about 69.5.
/// The rows at 69, 74 and 79 were tuned by sweeps (bench/sweep.csv); the
/// optimum is flat, e.g. 15k-20k primes are within 2% of each other at 70 digits.
/// With block sieving, M = 4 * 65536 is slightly better than 3 * 65536 there.
pub(super) const SIQS_PARAMETERS: &[(f64, usize, i64, u64)] = &[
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
pub(super) fn siqs_choose_parameters(n: &BigInt) -> (usize, i64, u64) {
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

/// Knuth-Schroeppel multiplier: the small squarefree k for which sieving kn
/// instead of n is expected to give the most smooth values.
///
/// For each k it scores the average log contribution of small primes to
/// g(x) = (ax+b)^2 - kn, minus the cost of kn being k times larger
/// (values grow by sqrt(k)): an odd prime p contributes 2 ln p / (p - 1) when
/// kn is a square mod p (two roots), ln p / p when p | k (one root), and 0
/// otherwise; 2 contributes 2 ln 2, ln 2 or ln 2 / 2 depending on kn mod 8.
pub(super) fn choose_multiplier(n: &BigInt) -> u64 {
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
