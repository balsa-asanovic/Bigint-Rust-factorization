use num_bigint::{BigInt, ToBigInt};
use num_traits::{One, Zero};
use num_prime::nt_funcs::is_prime;
use num_integer::{sqrt, Integer};
use std::fs::File;
use std::io::{self, BufWriter, BufReader, Write, BufRead};
use bitvec::prelude::*;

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

fn load_factor_base(filename: &str, n: &BigInt, num_primes: usize) -> io::Result<Vec<i32>> {
    let file = File::open(filename)?;
    let reader = BufReader::new(file);
    let mut factor_base = Vec::new();
    
    for line in reader.lines() {
        let prime: i32 = line?.parse().expect("Invalid number in primes file");
        if is_quadratic_residue(n, prime) {
            factor_base.push(prime);
            if factor_base.len() >= num_primes {
                break;
            }
        }
    }
    
    Ok(factor_base)
}

fn generate_factor_base(n: &BigInt, num_primes: usize) -> Vec<i32> {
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

fn is_quadratic_residue(n: &BigInt, p: i32) -> bool {
    let p_big = BigInt::from(p);
    
    let exp = (&p_big - BigInt::one()) / BigInt::from(2i32); // (p - 1) / 2

    // Euler's Criterion: n^((p-1)/2) ≡ 1 (mod p)
    n.modpow(&exp, &p_big) == BigInt::one()
}

fn is_b_smooth(num: &BigInt, factor_base: &[i32]) -> bool {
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

/// Compute n mod p (p fits in i32, so we can reduce n to a i32 as well)
fn mod_i32(n: &num_bigint::BigInt, p: i32) -> i32 {
    let p_big = p.to_bigint().unwrap();
    // (n % p_big) is a BigInt. Convert it to u64 (or directly to i32 if safe).
    // Since p fits into i32 and we are doing modulo p, the result must be < p and fits in i32.
    let (_, mod_res) = (n % &p_big).to_u64_digits();

    mod_res[0] as i32
}

/// Compute base^exp mod p for i32 with u64 intermediate to avoid overflow
fn mod_exp(base: i32, exp: i32, p: i32) -> i32 {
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
    result as i32
}

/// Compute modular square roots of n modulo p (p is a i32 prime).
/// Return either zero, one, or two solutions.
/// Implement Tonelli-Shanks or a simpler method if p is a special form prime.
fn modular_sqrt(n: &BigInt, p: i32) -> Vec<i32> {
    // Reduce n mod p
    let n_mod_p = mod_i32(n, p);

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
        if x2 as i32 == n_mod_p {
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
    let mut z = 2i32;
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
            t2i = (t2i as u64 * t2i as u64 % p as u64) as i32;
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
        r = (r as u64 * b as u64 % p as u64) as i32;
        c = (b as u64 * b as u64 % p as u64) as i32;
        t = (t as u64 * c as u64 % p as u64) as i32;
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
    x0: i32,
    p: i32,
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
        digits[0] as i32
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

fn calculate_threshold(factor_base: &[i32], n: &BigInt) -> f64 {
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

/// Main sieving function:
/// n: The large integer to factor.
/// factor_base: The primes to be used in the sieve.
/// range: How far from sqrt(n) we sieve on each side.
fn sieve_segment(n: &BigInt, factor_base: &[i32], range: i32) -> (Vec<(BigInt, BigInt)>, Vec<BitVec<u64>>) {
    let sqrt_n = integer_sqrt(n);
    println!("sqrt_n = {}", sqrt_n);

    // Adjust segment size based on factor base size
    let segment_size = (10000i32).min(range);
    let num_segments = if range == segment_size {
        range / segment_size
    } else {
        range / segment_size + 1
    };
    let mut all_smooth = Vec::new();
    // let mut exponent_matrix: Vec<Vec<u8>> = Vec::new();
    let mut exponent_matrix_bit: Vec<BitVec<u64>> = Vec::new();
    
    for segment in 0..num_segments {
        let seg_start = &sqrt_n + (segment * segment_size).to_bigint().unwrap()
                         - (range / 2).to_bigint().unwrap();
        let seg_end = if segment == num_segments - 1 {
            &sqrt_n + (range / 2)
        } else {
            seg_start.clone() + segment_size.to_bigint().unwrap()
        };

        if segment % 100 == 0 {
            println!("Processing segment {} of {}", segment + 1, num_segments);
        }
        
        let length = segment_size as usize;
        let mut values = Vec::with_capacity(length);
        let mut values_copy = Vec::with_capacity(length);

        // let mut exponent_matrix_segment = vec![vec![0u8; factor_base.len()]; length];
        let mut exponent_matrix_segment_bit: Vec<BitVec<u64>> = vec![
            BitVec::repeat(false, factor_base.len());
            length
        ];
        
        // Initialize sieve array
        for i in 0..length {
            let x = &seg_start + i.to_bigint().unwrap();
            let x2 = &x * &x;
            let val = if &x2 >= n {
                &x2 - n
            } else {
                n - &x2
            };

            values.push((x.clone(), val.clone()));
            values_copy.push(val.clone());
        }

        // Sieve with factor base
        let mut sieve_hits = 0;
        for (j, &p) in factor_base.iter().enumerate() {
            let solutions = modular_sqrt(n, p);
            for x0 in solutions {
                if let Some(offset) = align_position(x0, p, &seg_start, &seg_end) {
                    let mut pos = offset;
                    while pos < length {
                        while &values_copy[pos] % &p == BigInt::zero() {
                            // exponent_matrix_segment[pos][j] ^= 1;
                            let current_value = exponent_matrix_segment_bit[pos][j];
                            exponent_matrix_segment_bit[pos].set(j, !current_value);
                            values_copy[pos] /= p;
                        }
                        sieve_hits += 1;
                        pos += p as usize;
                    }
                }
            }
        }

        // println!("Total sieve hits: {}", sieve_hits);
        
        // Dynamic threshold calculation based on factor base size
        let expected_relations = (factor_base.len() as f64 * 1.1).ceil() as usize;

        // Check candidates for smooth numbers
        let mut k = 0;
        for l in values_copy {
            if l == BigInt::one() {
                let (x, val) = &values[k];
                all_smooth.push((x.clone(), val.clone()));
                // exponent_matrix.push(exponent_matrix_segment[k].clone());
                exponent_matrix_bit.push(exponent_matrix_segment_bit[k].clone());
                // Early exit if we have enough relations
                if all_smooth.len() >= expected_relations {
                    println!("Found sufficient relations: {}", all_smooth.len());
                    return (all_smooth, exponent_matrix_bit);
                }
            }
            k += 1;
        }
        if segment % 100 == 0 {
            println!("Currently at {} smooth numbers", all_smooth.len());
        }
    }
    
    (all_smooth, exponent_matrix_bit)
}

fn _find_smooth_numbers(factor_base: &[i32], smooth_candidates: Vec<(BigInt, BigInt)>) -> Vec<(BigInt, BigInt)> {
    let mut smooth_numbers = Vec::new();
    
    for (x, x2) in smooth_candidates {
        if is_b_smooth(&x2, factor_base) {
            smooth_numbers.push((x, x2));
        }
    }
    smooth_numbers
}

/*
fn build_exponent_matrix(smooth_numbers: &[(BigInt, BigInt)], factor_base: &[i32]) -> DMatrix<u8> {
    let rows = smooth_numbers.len();
    let cols = factor_base.len();
    
    // Initialize a dense matrix of zeros (all exponents mod 2 start as 0)
    let mut mat = DMatrix::from_element(rows, cols, 0u8);

    for (row, (_, x2)) in smooth_numbers.iter().enumerate() {
        let mut n = x2.clone();
        for (col, &p) in factor_base.iter().enumerate() {
            let p_big = BigInt::from(p);
            let mut exponent = 0u8;

            // Divide out all factors of p, toggling exponent mod 2
            if p == -1 {
                if n < BigInt::zero() {
                    exponent ^= 1;
                }
            }
            else {
                while &n % &p_big == BigInt::zero() {
                    n /= &p_big;
                    exponent ^= 1; // flip bit (mod 2)
                }
            }
            
            // Store the exponent mod 2 in the matrix
            mat[(row, col)] = exponent;
        }
    }

    mat
}
*/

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

fn fast_gaussian_elimination_mod2_bitmode(matrix: &mut Vec<BitVec<u64>>) -> Vec<Vec<usize>> {
    let mut marks = vec![false; matrix.len()];

    let mut rows = matrix.len();
    let mut cols = matrix[0].len();

    println!("Transposing the matrix");

    // Transpose the matrix to allow column operations
    let mut transpose: Vec<BitVec<u64>> = (0..cols)
        .map(|j| {
            let mut col = BitVec::with_capacity(rows);
            for i in 0..rows {
                col.push(matrix[i][j]);
            }
            col
        })
        .collect();

    rows = cols;
    cols = matrix.len();

    println!("Started column operations for Gaussian elimination");

    for i in 0..rows {
        for j in 0..cols {
            if transpose[i][j] {
                marks[j] = true;

                for k in (0..i).chain(i + 1..rows) {
                    if transpose[k][j] {
                        let row = transpose[i].clone();
                        transpose[k] ^= &row;
                    }
                }
                break;
            }
        }
    }

    let mut solution_vectors: Vec<Vec<usize>> = Vec::new();
    for i in 0..marks.len() {
        if !marks[i] {
            let mut ones_positions = vec![false; rows];
            for j in 0..rows {
                if transpose[j][i] {
                    ones_positions[j] = true;
                }
            }
            let mut solution_vector = vec![0; cols];
            solution_vector[i] = 1;
            for n in 0..cols {
                if marks[n] {
                    for m in 0..rows {
                        if transpose[m][n] && ones_positions[m] {
                            solution_vector[n] = 1;
                            break;
                        }
                    }
                }
            }
            solution_vectors.push(solution_vector);
        }
    }

    solution_vectors
}

fn find_factors_from_dependencies(
    smooth_numbers: &[(BigInt, BigInt)],
    solution_vector: &Vec<usize>,
    n: &BigInt,
) -> Option<(BigInt, BigInt)> {
    let mut x = BigInt::one();
    let mut y = BigInt::one();
    
    for i in 0..solution_vector.len() {
        if solution_vector[i] == 1 {
            let (ref xi, ref x2) = smooth_numbers[i];
            x = x * xi;
            y = y * x2;
        }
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

fn calculate_optimal_parameters(n: &BigInt) -> (usize, i32) {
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
    let sieve_range = (l_n * 2.0_f64.sqrt()).ceil() as i32;
    
    (factor_base_size, sieve_range)
}

fn quadratic_sieve(n: BigInt) -> Option<(BigInt, BigInt)> {
    let (mut factor_base_size, mut sieve_range) = calculate_optimal_parameters(&n);
    factor_base_size = 10000;
    sieve_range = 150000000;
    println!("Factor base size {}; Sieve range {}", factor_base_size, sieve_range);

    // let mut factor_base = generate_factor_base(&n, factor_base_size);
    let factor_base = match load_factor_base("primes.txt", &n, factor_base_size) {
        Ok(base) => base,
        Err(e) => {
            eprintln!("Error loading factor base: {}. Aborting.", e);
            return None;
        }
    };
    println!("Generated factor base of length {}", factor_base.len());
    // println!("Factor base {:?}", factor_base);

    let (smooth_numbers, mut exponent_matrix) = sieve_segment(&n, &factor_base, sieve_range);
    if smooth_numbers.len() < factor_base.len() - 2 {
        println!("Couldn't find enough smooth numbers, found only {}", smooth_numbers.len());
        return None;
    }
    // println!("Smooth numbers {:?}", smooth_numbers);

    // let mut matrix = build_exponent_matrix(&smooth_numbers, &factor_base);
    // println!("Built exponent matrix of dimenstion {} x {}", matrix.nrows(), matrix.ncols());
    // println!("Exponent matrix:");
    // _print_matrix(&matrix);

    // Compute null space vectors and try finding factors
    let solution_vectors = fast_gaussian_elimination_mod2_bitmode(&mut exponent_matrix);


    for solution_vector in solution_vectors {
        if let Some((factor1, factor2)) = find_factors_from_dependencies(&smooth_numbers, &solution_vector, &n) {
            return Some((factor1, factor2))
        }
    }


    // if let Some((factor1, factor2)) = find_factors_from_dependencies(&smooth_numbers, &solution_vectors[0], &n) {
    //    return Some((factor1, factor2))
    // }

    None
}

fn main() {
    use std::str::FromStr;

    // let n = BigInt::from_str("87463").expect("Invalid input number");
    // let n = BigInt::from_str("22112191").expect("Invalid input number");
    // let n = BigInt::from_str("983323723").expect("Invalid input number");
    // let n = BigInt::from_str("113102367570707").expect("Invalid input number");
    // let n = BigInt::from_str("325623473415852922194895995986883442085541801085386132337237").expect("Invalid input number");
    let n = BigInt::from_str("1767497181900566526866820090382275793007611").expect("Invalid input number");
    // let n = BigInt::from_str("119").expect("Invalid input number");

    // let n = BigInt::from_str("18925339779841046878049").expect("Invalid input number");

    if let Some((factor1, factor2)) = quadratic_sieve(n) {
        println!("Factors: {}, {}", factor1, factor2);
    } else {
        println!("Failed to factorize.");
    }
    
    // let filename = "primes.txt";
    
    // Generate first 10000 primes and save them
    // println!("Generating primes...");
    // if let Err(e) = generate_and_save_primes(filename, 2000000) {
    //     eprintln!("Error generating primes: {}", e);
    //     return;
    // }
    // println!("Primes saved to {}", filename);

    /*
    let mut matrix = vec![
        bitvec![u64, Lsb0; 1, 1, 0, 0],
        bitvec![u64, Lsb0; 1, 1, 0, 1],
        bitvec![u64, Lsb0; 0, 1, 1, 1],
        bitvec![u64, Lsb0; 0, 0, 1, 0],
        bitvec![u64, Lsb0; 0, 0, 0, 1]
    ];


    let solution_vectors = fast_gaussian_elimination_mod2_bitmode(&mut matrix);
    println!("Number of solution vectors {}", solution_vectors.len());
    for vector in solution_vectors {
        println!("{:?}", vector);
    }
    */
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
