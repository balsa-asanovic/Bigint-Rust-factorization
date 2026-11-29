use super::*;

/// x ^= y over whole u64 words. A plain loop like this is auto-vectorised by
/// the compiler, and unlike a 256-bit-chunk version it covers every word.
pub(super) fn xor_words(x: &mut [u64], y: &[u64]) {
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
pub(super) fn gf2_dependencies(rows: &[Vec<usize>], num_cols: usize) -> Vec<Vec<usize>> {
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
pub(super) struct IndexHasher(u64);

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

pub(super) type IndexSet = HashSet<usize, std::hash::BuildHasherDefault<IndexHasher>>;

/// The matrix left over by structured Gaussian elimination.
pub(super) struct ReducedMatrix {
    /// Columns (renumbered to `0..num_cols`) set in each remaining row.
    pub(super) rows: Vec<Vec<usize>>,
    /// Original relation index of each remaining row.
    pub(super) original: Vec<usize>,
    /// Row additions in the order done: (o, r) means row o += row r.
    pub(super) additions: Vec<(u32, u32)>,
    pub(super) num_relations: usize,
    pub(super) num_cols: usize,
}

impl ReducedMatrix {
    /// Turns a dependency of the reduced rows into one of the original relations.
    ///
    /// Replays the row additions backwards: if row o is in the set after
    /// "o += r", then before it the set also contains r (toggled, since a row
    /// counted twice cancels).
    pub(super) fn expand(&self, dependency: &[usize]) -> Vec<usize> {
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
pub(super) fn structured_gaussian_elimination(csr_matrix: &[BTreeSet<usize>], num_cols: usize, excess: usize) -> ReducedMatrix {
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
pub(super) fn find_factors_from_dependencies(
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
