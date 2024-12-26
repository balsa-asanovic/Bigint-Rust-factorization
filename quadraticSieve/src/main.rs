use num_bigint::{BigUint, ToBigUint};
use num_traits::{One, Zero, ToPrimitive};
use num_prime::nt_funcs::is_prime;
use num_integer::Integer;
use nalgebra::DMatrix;

fn integer_sqrt(n: &BigUint) -> BigUint {
    if *n <= BigUint::zero() {
        return BigUint::zero();
    }
    
    if *n == BigUint::one() {
        return BigUint::one();
    }
    
    let mut x = n.clone();
    let mut y = ((&x + BigUint::one()) >> 1usize).to_owned();
    
    while y < x {
        x = y.clone();
        y = ((&x + n / &x) >> 1usize).to_owned();
    }
    
    x
}

fn generate_factor_base(n: &BigUint, limit: u32) -> Vec<u32> {
    let mut factor_base = Vec::new();
    for p in 2..=limit {
        if is_prime(&p, None).probably() {
            // if is_quadratic_residue(n, p) {
            factor_base.push(p);
            // }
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

/// Compute approximate natural log of a BigUint.
/// For large integers, you might convert to f64 by using log10(n) and log10(e) relations,
/// or implement a more direct approach.
fn approximate_log(n: &BigUint) -> f64 {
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
        let val = n.to_u64_digits();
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
        let top_bits = shifted.to_u64_digits()[0];
        // f ≈ top_bits / 2^63
        // Why 2^63? Because we want f in [1,2).
        // n / 2^(bits-1) ~ (top_bits * 2^(bits-64)) / 2^(bits-1) = top_bits / 2^(64-1) = top_bits / 2^63.
        let f = (top_bits as f64) / (1u64 << 63) as f64;
        (bits as f64 - 1.0) * LN2 + f.ln()
    }
}

/// Compute n mod p (p fits in u32, so we can reduce n to a u32 as well)
fn mod_u32(n: &num_bigint::BigUint, p: u32) -> u32 {
    let p_big = p.to_biguint().unwrap();
    // (n % p_big) is a BigUint. Convert it to u64 (or directly to u32 if safe).
    // Since p fits into u32 and we are doing modulo p, the result must be < p and fits in u32.
    (n % &p_big).to_u64_digits()[0] as u32
}

/// Compute base^exp mod p for u32 with u64 intermediate to avoid overflow
fn mod_exp(base: u32, exp: u32, p: u32) -> u32 {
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
    result as u32
}

/// Compute modular square roots of n modulo p (p is a u32 prime).
/// Return either zero, one, or two solutions.
/// Implement Tonelli-Shanks or a simpler method if p is a special form prime.
fn modular_sqrt(n: &BigUint, p: u32) -> Vec<u32> {
    // Reduce n mod p
    let n_mod_p = mod_u32(n, p);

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
        if x2 as u32 == n_mod_p {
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
    let mut z = 2u32;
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
            t2i = (t2i as u64 * t2i as u64 % p as u64) as u32;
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
        r = (r as u64 * b as u64 % p as u64) as u32;
        c = (b as u64 * b as u64 % p as u64) as u32;
        t = (t as u64 * c as u64 % p as u64) as u32;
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
/// Given the start and end of the sieve in terms of x (BigUint),
/// find the first position in the sieve array >= x_start that satisfies x ≡ x0 (mod p).
fn align_position(
    x0: u32,
    p: u32,
    x_start: &BigUint,
    x_end: &BigUint
) -> Option<usize> {
    // We'll need to find the smallest x >= x_start such that x ≡ x0 (mod p).
    // Steps:
    // 1. Compute offset = (x0 - (x_start mod p)) mod p.
    // 2. The first hit is at x = x_start + offset.
    // Then positions increment by p.

    let p_big = p.to_biguint().unwrap();
    // x_start is &BigUint, p_big is BigUint, so use &p_big to get &BigUint
    let remainder = x_start % &p_big;
    let digits = remainder.to_u64_digits();
    let x_start_mod_p = if digits.is_empty() {
        0
    } else {
        digits[0] as u32
    };
    let offset = if x0 >= x_start_mod_p {
        x0 - x_start_mod_p
    } else {
        x0 + p - x_start_mod_p
    };

    // Now we need to ensure that x_start + offset <= x_end
    let x_start_offset = x_start + offset.to_biguint().unwrap();
    if x_start_offset > *x_end {
        return None;
    }
    Some(offset as usize)
}

/// Main sieving function:
/// n: The large integer to factor.
/// factor_base: The primes to be used in the sieve.
/// range: How far from sqrt(n) we sieve on each side.
fn sieve_segment(n: &BigUint, factor_base: &[u32], range: u32) -> Vec<(BigUint, BigUint)> {
    let sqrt_n = integer_sqrt(n);
    let x_start = if sqrt_n > range.to_biguint().unwrap() {
        &sqrt_n - range.to_biguint().unwrap()
    } else {
        // Ensure we don't go negative. If range is huge, handle carefully.
        BigUint::zero()
    };
    let x_end = &sqrt_n + range.to_biguint().unwrap();

    // Length of the sieve interval
    let length = (&x_end - &x_start).to_usize().expect("Range too large for usize");

    // Precompute values and their logs: val = x^2 - n
    // For large N and large ranges, consider memory constraints.
    let mut values = Vec::with_capacity(length);
    let mut logs = Vec::with_capacity(length);

    // We'll store the actual x values for later factorization attempts.
    // x_i = x_start + i
    for i in 0..length {
        let x = &x_start + i.to_biguint().unwrap();
        let x2 = &x * &x;
        let val = if &x2 >= n {
            &x2 - n
        } else {
            n - &x2
        };
        values.push((x, val.clone()));
        logs.push(approximate_log(&val));
    }

    // Now sieve with each prime in factor base
    for &p in factor_base {
        let solutions = modular_sqrt(n, p);
        for x0 in solutions {
            if let Some(offset) = align_position(x0, p, &x_start, &x_end) {
                // Walk through sieve_array at steps of p
                let mut pos = offset;
                while pos < length {
                    // Reduce log by ln(p) to indicate p divides the value
                    logs[pos] -= (p as f64).ln();
                    pos += p as usize;
                }
            }
        }
    }

    // After sieving, candidates with logs close to zero are likely smooth.
    // We'll pick a threshold. If logs[i] ~ 0, it suggests the product of factor_base primes
    // approximates val. This is a heuristic approach used in QS.
    // A tighter heuristic: Compare logs[i] after subtracting out.
    // For demonstration, let's pick a rough threshold:
    let threshold = 1.0; // This is arbitrary; tweak as needed

    let mut smooth_candidates = Vec::new();
    for (i, &l) in logs.iter().enumerate() {
        // If l is significantly reduced, this candidate may be smooth.
        if l < threshold {
            // Perform actual factorization to confirm smoothness:
            let (x, val) = &values[i];
            if is_b_smooth(val, factor_base) {
                smooth_candidates.push((x.clone(), val.clone()));
            }
        }
    }

    smooth_candidates
}

fn find_smooth_numbers(factor_base: &[u32], smooth_candidates: Vec<(BigUint, BigUint)>) -> Vec<(BigUint, BigUint)> {
    let mut smooth_numbers = Vec::new();
    
    for (x, x2) in smooth_candidates {
        if is_b_smooth(&x2, factor_base) {
            smooth_numbers.push((x, x2));
        }
    }
    smooth_numbers
}

fn build_exponent_matrix(smooth_numbers: &[(BigUint, BigUint)], factor_base: &[u32]) -> DMatrix<u8> {
    let rows = smooth_numbers.len();
    let cols = factor_base.len();
    
    // Initialize a dense matrix of zeros (all exponents mod 2 start as 0)
    let mut mat = DMatrix::from_element(rows, cols, 0u8);

    for (row, (_, x2)) in smooth_numbers.iter().enumerate() {
        let mut n = x2.clone();
        for (col, &p) in factor_base.iter().enumerate() {
            let p_big = BigUint::from(p);
            let mut exponent = 0u8;

            // Divide out all factors of p, toggling exponent mod 2
            while &n % &p_big == BigUint::zero() {
                n /= &p_big;
                exponent ^= 1; // flip bit (mod 2)
            }
            
            // Store the exponent mod 2 in the matrix
            mat[(row, col)] = exponent;
        }
    }

    mat
}

/// Performs Gaussian elimination over GF(2) (modulo 2 field)
/// 
/// # Arguments
/// 
/// * `matrix` - A mutable matrix of u8 values (0 or 1)
/// 
/// # Returns
/// 
/// * Reduced row echelon form matrix in GF(2)
fn gaussian_elimination_mod2(mut matrix: DMatrix<u8>) -> DMatrix<u8> {
    let rows = matrix.nrows();
    let cols = matrix.ncols();
    let mut pivot_row = 0;

    for col in 0..cols {
        // Find a row with a 1 in the current column
        let pivot_row_candidate = (pivot_row..rows)
            .find(|&r| matrix[(r, col)] == 1);

        // If no pivot found in this column, continue to next column
        let swap_row = match pivot_row_candidate {
            Some(row) => row,
            None => continue,
        };

        // Swap rows if pivot is not in current pivot row
        if swap_row != pivot_row {
            matrix.swap_rows(pivot_row, swap_row);
        }

        // Eliminate 1s in this column from other rows
        for r in 0..rows {
            if r != pivot_row && matrix[(r, col)] == 1 {
                // XOR the entire row to eliminate the 1
                for c in col..cols {
                    matrix[(r, c)] ^= matrix[(pivot_row, c)];
                }
            }
        }

        pivot_row += 1;
        
        // Stop if we've processed all rows
        if pivot_row >= rows {
            break;
        }
    }

    matrix
}

/// Calculates null space (kernel) solutions for a matrix in GF(2)
/// 
/// # Arguments
/// 
/// * `matrix` - The original matrix before Gaussian elimination
/// 
/// # Returns
/// 
/// * A vector of null space basis vectors (each vector is a column vector)
fn calculate_null_space(matrix: &mut DMatrix<u8>) -> Vec<DMatrix<u8>> {
    let rows = matrix.nrows();
    let cols = matrix.ncols();
    
    // Perform Gaussian elimination
    let reduced = gaussian_elimination_mod2(matrix.clone());

    // println!("Reduced matrix:");
    // print_matrix(&reduced);
    
    // Track pivot columns and free columns
    let mut pivot_columns = Vec::new();
    let mut free_columns = Vec::new();
    
    // Identify pivot and free columns
    let mut pivot_row = 0;
    for col in 0..cols {
        // Check if this column has a pivot
        let has_pivot = pivot_row < rows && reduced[(pivot_row, col)] == 1;
        
        if has_pivot {
            pivot_columns.push(col);
            pivot_row += 1;
        } else {
            free_columns.push(col);
        }
        
        if pivot_row >= rows {
            break;
        }
    }
    
    // Generate null space basis vectors
    let mut null_space_vectors = Vec::new();
    
    // For each free column, create a basis vector
    for free_col in &free_columns {
        let mut null_vector = DMatrix::zeros(cols, 1);
        null_vector[(*free_col, 0)] = 1; // Set the free column to 1
        
        // Calculate values for pivot columns
        for (idx, &pivot_col) in pivot_columns.iter().enumerate() {
            // Find the corresponding row in the reduced matrix
            let row = idx;
            
            // Compute the value for this pivot column
            let mut value = 0;
            for &fc in &free_columns {
                if fc == *free_col {
                    continue;
                }
                value ^= reduced[(row, fc)] & null_vector[(fc, 0)];
            }
            
            null_vector[(pivot_col, 0)] = value;
        }
        
        null_space_vectors.push(null_vector);
    }
    
    null_space_vectors
}

fn find_factors_from_dependencies(
    smooth_numbers: &[(BigUint, BigUint)],
    dependency_vector: &DMatrix<u8>,
    n: &BigUint,
) -> Option<(BigUint, BigUint)> {
    // Extract the column vector (first column)
    let dependency_column = dependency_vector.column(0);

    let mut x = BigUint::one();
    let mut y = BigUint::one();
    
    for (i, &bit) in dependency_column.iter().enumerate() {
        if bit == 1 {
            let (ref xi, ref x2) = smooth_numbers[i];
            x = (x * xi) % n;
            y = (y * x2) % n;
        }
    }

    // Compute y = x² mod n to verify perfect square property
    y = (&x * &x) % n;

    // GCD computation (could be extracted to a separate function)
    let gcd = |a: &BigUint, b: &BigUint| -> BigUint {
        a.gcd(b)
    };

    // Try both x+y and x-y for potential factors
    let candidates = [
        &x + &y,  // larger + smaller
        if &x > &y { &x - &y } else { &y - &x }
    ];

    for candidate in &candidates {
        let potential_factor = gcd(candidate, n);
        if potential_factor != BigUint::one() && potential_factor != *n {
            return Some((potential_factor.clone(), n / potential_factor));
        }
    }

    None
}

fn quadratic_sieve(n: BigUint) -> Option<(BigUint, BigUint)> {
    let factor_base = generate_factor_base(&n, 200000); // Limit to primes ≤ 100
    println!("Generated factor base");
    let smooth_candidates = sieve_segment(&n, &factor_base, 210000);
    println!("Generated smooth candidates {:?}", smooth_candidates);
    let smooth_numbers = find_smooth_numbers(&factor_base, smooth_candidates);
    println!("Generated smooth numbers {:?}", smooth_numbers);
    // println!("Factor base: {:?}", factor_base);
    // println!("Smooth numbers: {:?}", smooth_numbers);
    let mut matrix = build_exponent_matrix(&smooth_numbers, &factor_base);
    println!("Built exponent matrix");

    // Compute null space
    let null_space = calculate_null_space(&mut matrix);

    println!("Null Space Basis Vectors:");
    for (_i, vec) in null_space.iter().enumerate() {
        // println!("Vector {}:\n{}", i + 1, vec);
        if let Some((factor1, factor2)) = find_factors_from_dependencies(&smooth_numbers, vec, &n) {
            println!("Factors found: {} and {}", factor1, factor2);
            break;
        }
    }

    None
}

fn main() {
    use std::str::FromStr;

    let n = BigUint::from_str("34546992610361036847835100427543306865267503156375127007033365951919384469822000147486603773").expect("Invalid input number");
    // let n = BigUint::from_str("119").expect("Invalid input number");
    
    if let Some((factor1, factor2)) = quadratic_sieve(n) {
        println!("Factors: {}, {}", factor1, factor2);
    } else {
        println!("Failed to factorize.");
    }
}

/// Utility function to print a matrix in a readable format
fn print_matrix(matrix: &DMatrix<u8>) {
    for r in 0..matrix.nrows() {
        for c in 0..matrix.ncols() {
            print!("{} ", matrix[(r, c)]);
        }
        println!();
    }
}
