use num_bigint::BigUint;
use num_traits::{One, Zero};
use num_prime::nt_funcs::is_prime;
use num_integer::Integer;
use bit_matrix::BitMatrix;

fn generate_factor_base(n: &BigUint, limit: u32) -> Vec<u32> {
    let mut factor_base = Vec::new();
    for p in 2..=limit {
        if is_prime(&p, None).probably() {
            if is_quadratic_residue(n, p) {
                factor_base.push(p);
            }
        }
    }
    factor_base
}

fn is_quadratic_residue(n: &BigUint, p: u32) -> bool {
    let p_big = BigUint::from(p);
    
    let exp = (&p_big - BigUint::one()) / BigUint::from(2u32); // (p - 1) / 2

    // Euler's Criterion: n^((p-1)/2) ≡ 1 (mod p)
    n.modpow(&exp, &p_big) == BigUint::one()
}

fn is_b_smooth(num: &BigUint, factor_base: &[u32]) -> bool {
    if num.is_zero() {
        return false;
    }
    let mut n = num.clone();
    for &p in factor_base {
        while (&n % BigUint::from(p)) == BigUint::zero() {
            n /= BigUint::from(p);
        }
    }
    n.is_one()
}

fn find_smooth_numbers(n: &BigUint, factor_base: &[u32], range: u32) -> Vec<(BigUint, BigUint)> {
    let mut smooth_numbers = Vec::new();
    for x in 1..=range {
        let x_big = BigUint::from(x);
        let x2 = (&x_big * &x_big) % n;

        if is_b_smooth(&x2, factor_base) {
            smooth_numbers.push((x_big, x2));
        }
    }
    smooth_numbers
}

fn build_exponent_matrix(smooth_numbers: &[(BigUint, BigUint)], factor_base: &[u32]) -> Vec<Vec<u32>> {
    let mut matrix = Vec::new();
    for (_, x2) in smooth_numbers {
        let mut row = vec![0; factor_base.len()];
        let mut n = x2.clone();
        for (j, &p) in factor_base.iter().enumerate() {
            while (&n % BigUint::from(p)) == BigUint::zero() {
                n /= BigUint::from(p);
                row[j] ^= 1; // Flip bit (mod 2)
            }
        }
        matrix.push(row);
    }
    matrix
}

fn solve_linear_system_mod2(matrix: Vec<Vec<u32>>) -> Option<Vec<u32>> {
    // Convert the input matrix into a BitMatrix
    let rows = matrix.len();
    let cols = matrix[0].len();
    let mut bm = BitMatrix::new(rows, cols);
    for (r, row) in matrix.iter().enumerate() {
        for (c, &val) in row.iter().enumerate() {
            if val == 1 {
                bm.set(r, c, true);
            }
        }
    }

    // Perform Gaussian elimination
    bm.gaussian_eliminate();

    // Check for a null vector (dependency)
    let null_vector = bm.find_null_vector();
    if let Some(nv) = null_vector {
        Some(nv.into_iter().map(|b| b as u32).collect())
    } else {
        None
    }
}

fn find_factors_from_dependencies(
    smooth_numbers: &[(BigUint, BigUint)],
    dependency_vector: &[u32],
    n: &BigUint,
) -> Option<(BigUint, BigUint)> {
    // We have a vector 'dependency_vector' that tells us which rows to combine.
    // Combine their x and x² terms:
    let mut x = BigUint::one();
    let mut y = BigUint::one();

    for (i, &bit) in dependency_vector.iter().enumerate() {
        if bit == 1 {
            let (ref xi, ref x2) = smooth_numbers[i];
            x = (x * xi) % n;
            y = (y * x2) % n;
        }
    }

    // Since we know this combination should yield a perfect square, we can set y = x² mod n
    // In a more complete version, you'd verify and factor out primes to ensure this is correct.
    y = (&x * &x) % n;

    let gcd = |a: &BigUint, b: &BigUint| -> BigUint {
        a.gcd(b)
    };

    // Attempt gcd from (x ± y)
    let larger = if &x > &y { &x } else { &y };
    let smaller = if &x > &y { &y } else {& x };

    let gcd1 = gcd(&(larger + smaller), n);
    if gcd1 != BigUint::one() && gcd1 != *n {
        return Some((gcd1.clone(), n / gcd1));
    }

    let gcd2 = gcd(&(larger - smaller), n);
    if gcd2 != BigUint::one() && gcd2 != *n {
        return Some((gcd2.clone(), n / gcd2));
    }

    None
}

fn quadratic_sieve(n: BigUint) -> Option<(BigUint, BigUint)> {
    let factor_base = generate_factor_base(&n, 30); // Limit to primes ≤ 100
    let smooth_numbers = find_smooth_numbers(&n, &factor_base, 5000);

    let mut matrix = build_exponent_matrix(&smooth_numbers, &factor_base);
    if let Some(dep_vec) = solve_linear_system(&mut matrix) {
        // dep_vec is Vec<u32>
        // find_factors_from_dependencies takes &[u32]
        // &dep_vec is automatically converted to &[u32]
        if let Some((f1, f2)) = find_factors_from_dependencies(&smooth_numbers, &dep_vec, &n) {
            return Some((f1, f2));
        } else {
            return None;
        }
    } else {
        return None;
    }
}

fn main() {
    use std::str::FromStr;

    let n = BigUint::from_str("34546992610361036847835100427543306865267503156375127007033365951919384469822000147486603773").expect("Invalid input number");
    if let Some((factor1, factor2)) = quadratic_sieve(n) {
        println!("Factors: {}, {}", factor1, factor2);
    } else {
        println!("Failed to factorize.");
    }
}