use super::*;

/// Structure to represent polynomial
#[derive(Clone)]
pub(super) struct Poly {
    coefficients: Vec<BigInt>,
    a: BigInt,
    b: BigInt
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
pub(super) fn siqs_trial_division(mut n: BigInt, factor_base: &[i64], roots: &SieveRoots, j: u32, range_mod: &[u32], reciprocals: &[u64], large_prime_bound: u64) -> Option<(Exponents, BTreeSet<usize>, u64)> {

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
pub(super) fn siqs_first_poly(n: &BigInt, m: i64, factor_base: &Vec<i64>, mod_squares: &Vec<Vec<i64>>) -> (Poly, Poly, Vec<BigInt>, SieveRoots) {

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
pub(super) type Exponents = Vec<(u32, u8)>;

/// Sum of two sorted sparse exponent lists (the product of the two values)
pub(super) fn add_exponents(a: &Exponents, b: &Exponents) -> Exponents {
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

/// Marks a factor base prime that divides a, and is therefore not sieved
pub(super) const NO_ROOT: u32 = u32::MAX;

/// Block size for sieving small primes: the L1 data cache size
pub(super) const SIEVE_BLOCK: usize = 32 * 1024;

/// Where the sieving time goes, summed over all polynomials
#[derive(Default)]
pub(super) struct SieveProfile {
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
pub(super) struct AddElapsed<'a>(&'a mut std::time::Duration, Instant);

impl Drop for AddElapsed<'_> {
    fn drop(&mut self) {
        *self.0 += self.1.elapsed();
    }
}

/// Sieve roots for the current polynomial, plus the per-a table used to move
/// them to the next polynomial (Contini's "Bainv" array).
pub(super) struct SieveRoots {
    root1: Vec<u32>,
    root2: Vec<u32>,
    bainv: Vec<Vec<u32>>,
}

/// g(x) = (ax + b)^2 - n and h(x) = ax + b, so that h(x)^2 = g(x) (mod n)
pub(super) fn siqs_make_polys(n: &BigInt, a: &BigInt, b: &BigInt) -> (Poly, Poly) {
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
pub(super) fn siqs_next_poly(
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

/// Use AVX2 for the root updates when the CPU has it (see [`set_simd`])
pub(super) static USE_SIMD: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

/// Allows (the default) or forbids AVX2 code paths even on CPUs that have
/// AVX2. Results are the same either way; this is for testing and comparison.
pub fn set_simd(enabled: bool) {
    USE_SIMD.store(enabled, std::sync::atomic::Ordering::Relaxed);
}

/// Moves every sieve root by -d (z_positive: b grew) or +d mod p, leaving
/// NO_ROOT entries alone. Uses the AVX2 build of the same code when the CPU
/// supports it, decided at run time, so the binary still runs on CPUs (or
/// architectures) without AVX2.
pub(super) fn update_roots(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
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
pub(super) unsafe fn update_roots_avx2(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
    update_roots_kernel(root1, root2, delta, primes, z_positive);
}

/// Branchless root update, written so the compiler can vectorise it.
/// Moving by +d is the same as moving by -(p - d), so both directions
/// compute t = r - e with e in 1..=p, then add p back when t went negative
/// (all values are below 2^31, so the sign bit is a borrow flag).
#[inline(always)]
pub(super) fn update_roots_kernel(root1: &mut [u32], root2: &mut [u32], delta: &[u32], primes: &[u32], z_positive: bool) {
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
pub(super) struct SieveShared<'a> {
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
pub(super) type FoundRelation = (BigInt, BigInt, Exponents, BTreeSet<usize>, u64);

/// One sieving thread. Works through its own polynomial families (each
/// thread picks its own random a) and sends every relation it finds, full or
/// partial, to the collecting thread. Stops when `done` is set or the
/// receiver is gone.
pub(super) fn siqs_worker(shared: &SieveShared, done: &std::sync::atomic::AtomicBool, obs: &dyn Observer, tx: std::sync::mpsc::Sender<FoundRelation>) -> SieveProfile {
    use std::sync::atomic::Ordering;
    let SieveShared { n, factor_base, range, limit, first_sieved, small_end, .. } = *shared;
    let logs = &shared.logs;

    // Reused for every polynomial instead of being reallocated
    let mut sieve_arr: Vec<u8> = vec![0; 2 * range as usize + 1];
    let mut next_hit: Vec<[usize; 2]> = vec![[usize::MAX; 2]; small_end];
    let range_mod = &shared.range_mod;

    let mut poly_num = 0;
    let mut g = Poly { coefficients: Vec::new(), a: BigInt::zero(), b: BigInt::zero() };
    // Placeholders until the first polynomial is made (poly_num == 0)
    #[allow(unused_assignments)]
    let mut h = Poly { coefficients: Vec::new(), a: BigInt::zero(), b: BigInt::zero() };
    let mut b_arr = Vec::new();
    let mut roots = SieveRoots { root1: Vec::new(), root2: Vec::new(), bainv: Vec::new() };
    let mut profile = SieveProfile::default();

    'polys: while !done.load(Ordering::Relaxed) && !obs.cancelled() {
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
/// Stops early, with fewer relations than needed, if `obs` reports cancellation.
pub(super) fn siqs_sieve(n: &BigInt, factor_base: &Vec<i64>, range: i64, lp_multiplier: u64, threads: usize, slack: Option<u64>, obs: &dyn Observer) -> (Vec<(BigInt, BigInt, Exponents)>, Vec<BTreeSet<usize>>) {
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
    obs.log(&format!("Sieve profile: setup {:?}", setup_start.elapsed()));
    let loop_start = Instant::now();

    let done = std::sync::atomic::AtomicBool::new(false);
    std::thread::scope(|scope| {
        let (tx, rx) = std::sync::mpsc::channel::<FoundRelation>();
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let tx = tx.clone();
                let (shared, done) = (&shared, &done);
                scope.spawn(move || siqs_worker(shared, done, obs, tx))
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

            smooth_numbers.push((u, v, exponents));
            csr_matrix.push(indices);
            obs.progress(&Progress {
                stage: "Quadratic sieve: collecting relations".into(),
                done: smooth_numbers.len() as f64,
                total: Some(expected_relations as f64),
            });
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

    obs.log(&format!("Sieve profile: polynomial loop {:?} on {} threads", loop_start.elapsed(), threads));
    obs.log(&format!("Sieve profile: {} polynomials, {} candidates, {} full + {} combined relations, {} partials",
        profile.polys, profile.candidates, full_count, combined_count, partials.len()));
    obs.log(&format!("Sieve profile (summed over threads): polynomials {:?} (new a: {:?}), sieving {:?}, scanning {:?} of which checking candidates {:?}",
        profile.poly_time, profile.first_poly_time, profile.sieve_time, profile.scan_time, profile.check_time));

    (smooth_numbers, csr_matrix)
}
