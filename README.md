# Big Number Factorization in Rust

This repository contains the practical implementations of various integer factorization methods as part of my master's thesis on Big Number Factorization. The implementations serve as empirical validation for the theoretical frameworks discussed in the academic paper.

The main part is the **quadratic sieve**, a self-initialising multiple-polynomial implementation (SIQS) that factors an 80-digit semiprime in a little over two minutes on a four-core desktop CPU. It is described in detail [below](#quadratic-sieve).

## Implemented Methods

### 1. Trial Division
- Basic factorization method testing divisibility up to the square root
- Suitable for small numbers and educational purposes
- Demonstrates the fundamental concepts of factorization

### 2. Fermat's Method
- Based on the representation of odd numbers as a difference of squares
- Efficient for numbers that are products of two factors close to each other

### 3. Pollard's Rho Algorithm
- Probabilistic factorization method, effective for numbers with small prime factors
- Includes both Floyd's cycle finding and Brent's variant
- `pollardRhoParallel` runs several Brent walks with different polynomials in parallel threads

### 4. Quadratic Sieve
- The fastest general-purpose method here, for numbers of roughly 40 to 100 digits
- Self-initialising polynomials, large prime variation, structured Gaussian elimination, multithreaded sieving; see the next section

## Quadratic Sieve

### How it works

The quadratic sieve looks for many congruences u² ≡ v (mod n) where v factors completely over a set of small primes, the *factor base*. Each such *relation* gives a vector of exponents mod 2. With more relations than primes, some subset has exponent vectors summing to zero mod 2. Multiplying those relations gives x² ≡ y² (mod n), and gcd(x − y, n) is then a factor of n with probability about 1/2.

1. **Factor base**: the primes p up to a bound for which n is a square mod p (only those can divide u² − n).
2. **Sieving**: for each polynomial g(x) = (ax + b)² − n, find the x in [−M, M] where g(x) is likely to be smooth. Instead of dividing every value, add log p at every x where p divides g(x) (the x ≡ root mod p) and keep the positions whose log sum is close to log |g(x)|.
3. **Trial division** of those candidates gives the exponent vectors.
4. **Linear algebra** over GF(2) finds the dependencies.
5. **Square root**: each dependency gives x and y, and gcd(x ± y, n) a factor.

### Implementation

| Part | Method |
|---|---|
| Polynomials | Self-initialising QS (Contini). a is a product of factor base primes chosen so that a ≈ √(2n)/M; each a gives 2^(s−1) polynomials b, reached in Gray-code order, so switching polynomials only adds a precomputed value to every root mod p. |
| Multiplier | Knuth–Schroeppel: sieve kn for the small squarefree k that maximises the expected contribution of small primes. |
| Sieve | Byte array of rounded log₂ p sums. Primes below 32 KB (the L1 cache size) are sieved one 32 KB block at a time; larger primes in a single pass. Candidates are found by scanning 64 cells at a time. |
| Trial division | Only the primes whose roots match x are divided out; whether a root matches is tested with a precomputed reciprocal per prime instead of a division. |
| Large primes | Relations that are smooth apart from one prime up to 64 · p_max are kept; two with the same large prime combine into a full relation. |
| Threads | Each thread sieves its own polynomial families; the main thread collects relations, removes duplicates and pairs partial relations. |
| Matrix reduction | Structured Gaussian elimination (Pomerance and Smith, "created catastrophes"): remove singletons and excess rows, pivot out rows with one active column, and make the heaviest columns inactive when stuck. At 75 digits a 30,208 × 30,001 matrix shrank to 3,503 × 3,439 in under a second. |
| Dense elimination | Gaussian elimination over GF(2) after Koç and Arachchige, on rows packed into 64-bit words. |
| Square root | Computed mod n from the halved exponent sums, without ever forming the full product. |

### Results

Balanced semiprimes (two primes of equal size, from [`quadraticSieve/bench/numbers.txt`](quadraticSieve/bench/numbers.txt)), on an Intel Core i5-4670K (Haswell, 4 cores, 3.4 GHz) under Windows 11, release build, 4 threads. Times are averages of 3 runs for 40–70 digits and single runs for 75 and 80 digits.

| Digits | Factor base | Sieve interval M | Multiplier k | Relations | Sieving | Linear algebra | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | 567 | 65,536 | 13 | 768 | 0.05 s | 0.02 s | **0.08 s** |
| 45 | 1,008 | 65,536 | 2 | 1,280 | 0.14 s | 0.03 s | **0.20 s** |
| 50 | 1,575 | 65,536 | 29 | 1,792 | 0.19 s | 0.07 s | **0.28 s** |
| 55 | 2,894 | 196,608 | 1 | 3,072 | 0.53 s | 0.12 s | **0.67 s** |
| 60 | 5,302 | 196,608 | 1 | 5,632 | 1.56 s | 0.24 s | **1.83 s** |
| 65 | 10,864 | 196,608 | 7 | 11,008 | 4.00 s | 0.51 s | **4.55 s** |
| 70 | 17,860 | 262,144 | 11 | 18,176 | 13.0 s | 1.1 s | **14.2 s** |
| 75 | 24,360 | 262,144 | 1 | 24,576 | 32.4 s | 2.1 s | **34.5 s** |
| 80 | 40,787 | 262,144 | 1 | 40,960 | 125 s | 10 s | **136 s** |

### Optimization history

How each step changed the total time, measured with the same harness on the same machine (each row is one or a few commits; all raw runs are in [`bench/results.csv`](quadraticSieve/bench/results.csv)). The original version was only measured up to 55 digits, as larger inputs took too long.

| Step | 40 digits | 55 digits | 70 digits | 80 digits |
|---|---:|---:|---:|---:|
| Original thesis version | 61.6 s | 1319 s | | |
| Keep negative g(x) values (sign as an extra matrix column) | 30.9 s | 439 s | | |
| Byte log sieve instead of BigInt values | 2.39 s | 15.8 s | | |
| Root updates with integer additions (true self-initialisation) | 1.83 s | 6.72 s | | |
| Trial division guided by the sieve roots | 0.51 s | 4.58 s | | |
| Better choice of a, fixing a crash for small n | 0.62 s | 6.41 s | 314 s | 2779 s |
| Packed linear algebra, duplicate relations removed | 0.75 s | 5.75 s | 264 s | 1938 s |
| Structured Gaussian elimination (Pomerance–Smith) | | | 263 s | 1788 s |
| Large prime variation | 0.50 s | 3.82 s | 151 s | 1213 s |
| Sparse exponent vectors, faster scan, tuned parameter table | 0.36 s | 2.52 s | 104 s | 825 s |
| Block sieving for small primes | 0.32 s | 1.79 s | 76.8 s | 735 s |
| Multithreaded sieving (4 threads) | 0.15 s | 0.68 s | 20.7 s | 189 s |
| Multiplier, division-free trial division, cheaper polynomial switching, retuning | **0.08 s** | **0.67 s** | **14.2 s** | **136 s** |

Linear algebra alone went from 974–1282 s at 75–80 digits (dense elimination with unpacked rows) to 2–10 s.

Some things were tried and not kept: a bucket sieve for large primes (8% faster on one thread, 10–15% slower on four), and AVX2 for the root updates, which is used when the CPU supports it but makes no measurable difference now that root updates are about 1% of the time.

### Usage

```bash
cd quadraticSieve
cargo build --release
./target/release/quadraticSieve [options] [n]
```

Without `n` it factors a built-in 80-digit example. Options (mainly for experiments):

| Option | Meaning |
|---|---|
| `--threads=N` | sieving threads (default: all logical CPUs) |
| `--fb=N`, `--m=N` | factor base size and sieve half-width M (default: from a table by size of n) |
| `--lp=N` | large prime bound as a multiple of the largest factor base prime (1 = off) |
| `--k=N` | Knuth–Schroeppel multiplier (default: chosen automatically, 1 = none) |
| `--slack=N` | sieve threshold slack in bits |
| `--no-reduce` | skip structured Gaussian elimination |
| `--no-simd` | don't use AVX2 even if the CPU has it |

### Benchmarking

[`quadraticSieve/bench/run_bench.py`](quadraticSieve/bench/run_bench.py) runs the binary on the numbers in `bench/numbers.txt`, checks the factors and appends the timings to `bench/results.csv`:

```bash
cd quadraticSieve
python bench/run_bench.py --label my-change --min-digits 40 --max-digits 70 --runs 3
python bench/run_bench.py --label fb20k "--args=--fb=20000" --out sweep.csv
```

Parameter sweeps are logged separately in `bench/sweep.csv`.

## Getting Started

### Prerequisites
```bash
# Install Rust (if not already installed)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

### Building
Each method is a separate Cargo project. Build and run one from its directory, for example:
```bash
cd quadraticSieve
cargo build --release
```

## Performance Comparison

| Method           | Optimal Number Size | Time Complexity    | Space Complexity   |
|-----------------|---------------------|-------------------|-------------------|
| Trial Division  | < 10^6             | O(√n)             | O(1)             |
| Fermat          | < 10^12            | O(n^1/4)          | O(1)             |
| Pollard Rho     | < 10^30            | O(n^1/4)          | O(1)             |
| Quadratic Sieve | < 10^100           | L(n)[1/2, 1+o(1)] | L(n)[1/2, o(1)]  |

## Project Structure
```
trialDivision/          trial division
fermatsFactorization/   Fermat's method
pollardRho/             Pollard's rho (Floyd and Brent)
pollardRhoParallel/     parallel Pollard-Brent
quadraticSieve/         self-initialising quadratic sieve
├── src/main.rs
└── bench/              benchmark numbers, runner and results
```

## Academic Context

This implementation is part of a master's thesis on Big Number Factorization. The thesis explores both theoretical foundations and practical implementations of various factorization methods, with a focus on performance analysis and optimization techniques.

## Contributing

While this is primarily an academic project, contributions and suggestions are welcome. Please feel free to:
1. Open issues for bugs or enhancement suggestions
2. Submit pull requests with improvements
3. Share feedback on implementation strategies

## License

This project is licensed under the MIT License - see the LICENSE file for details.


## Contact

For academic inquiries or collaboration opportunities, please reach out through:
- GitHub Issues
- balsaasanovic95@gmail.com
