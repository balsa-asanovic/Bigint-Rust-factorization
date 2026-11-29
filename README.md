# Big Number Factorization in Rust

This repository contains the practical implementations of various integer factorization methods as part of my master's thesis on Big Number Factorization. The implementations serve as empirical validation for the theoretical frameworks discussed in the academic paper.

The main part is the **quadratic sieve**, a self-initialising multiple-polynomial implementation (SIQS) that factors an 80-digit semiprime in a little over two minutes on a four-core desktop CPU. It is described in detail [below](#quadratic-sieve).

All methods are available as a desktop app and as a command-line tool, for Windows, Linux and macOS.

## Download

Get the archive for your system from the [latest release](https://github.com/balsa-asanovic/Bigint-Rust-factorization/releases/latest):

| System | Archive |
|---|---|
| Windows (64-bit) | `factorization-<version>-x86_64-pc-windows-msvc.zip` |
| Linux (64-bit) | `factorization-<version>-x86_64-unknown-linux-gnu.tar.gz` |
| macOS, Apple Silicon (M1 and later) | `factorization-<version>-aarch64-apple-darwin.tar.gz` |
| macOS, Intel | `factorization-<version>-x86_64-apple-darwin.tar.gz` |

Each archive holds the desktop app (`factorize-gui`, or `Factorization.app` on macOS) and the command-line tool (`factorize`). Nothing needs installing. The archive unpacks into a folder of its own, so on Linux and macOS:

```bash
tar xzf factorization-<version>-<platform>.tar.gz
cd factorization-<version>-<platform>
./factorize          # or ./factorize-gui
```

The programs are not code-signed, so the first start shows a warning:
- **Windows**: SmartScreen says "Windows protected your PC". Click *More info*, then *Run anyway*.
- **macOS**: "cannot be opened because the developer cannot be verified". Right-click the app, choose *Open*, then *Open* again. Or remove the quarantine flag in Terminal: `xattr -dr com.apple.quarantine Factorization.app factorize`.

### Desktop app

Enter a number, pick a method and press **Factor** (or **Enter**). The progress bar shows how far the run is and roughly how long is left; for Fermat's method and Pollard's rho the time needed can't be known in advance, so they show an iteration count instead. **Cancel** (or **Esc**) stops a run at any point. Right-click the number field for cut, copy and paste, and a result to copy its factors. The app has the same look and keyboard shortcuts as the terminal screen: ↑/↓ to change the method, +/- for threads.

### Command line

Run `factorize` without arguments for the interactive screen: type or paste a number, choose a method with ↑/↓ and threads with +/-, and press **Enter**. It shows a progress bar with the time left, and keeps a list of results; **Esc** cancels a run, **Ctrl+C** quits, and the results stay printed in the terminal afterwards.

```
  ┏━╸┏━┓┏━╸╺┳╸┏━┓┏━┓╻╺━┓┏━╸
  ┣╸ ┣━┫┃   ┃ ┃ ┃┣┳┛┃┏━┛┣╸
  ╹  ╹ ╹┗━╸ ╹ ┗━┛╹┗╸╹┗━╸┗━╸
  Integer factorization  ·  trial division, Fermat, Pollard's rho, quadratic sieve
╭ Number ───────────────────────────────────────────────────────────────────╮
│ 1000000016000000063                                                       │
╰──────────────────────────────────────────────────────────────── 19 digits ╯
╭ Method ────────────────────╮╭─────────────────────────────────────────────╮
│▶ Auto                      ││ Auto                                        │
│  Trial division            ││ Picks methods by size: the fastest choice   │
│  Fermat's method           ││ for any number                              │
│  Pollard's rho (Floyd)     ││                                             │
│  Pollard's rho (Brent)     ││ Threads: 4 of 4   (+/- to change)           │
│  Quadratic sieve           ││                                             │
╰────────────────────────────╯╰─────────────────────────────────────────────╯
```

With a number it factors it directly and prints the result, which suits scripts:

```bash
factorize 1000000016000000063
factorize -m qs 1376829625845551753637333535739511306397
factorize --help
```

```
1376829625845551753637333535739511306397 = 18743702525797846061 * 73455584559697097777
Factors: 18743702525797846061, 73455584559697097777
Time: 0.064 s (Quadratic sieve)
```

| Option | Meaning |
|---|---|
| `-m`, `--method` | `auto` (default), `trial`, `fermat`, `rho`, `brent` or `qs` |
| `-t`, `--threads` | threads for Pollard-Brent and the quadratic sieve (default: all CPUs) |
| `-v`, `--verbose` | print details: quadratic sieve parameters, timings |
| `-q`, `--quiet` | no progress bar |
| `--no-simd` | don't use AVX2 even if the CPU has it |

The progress bar goes to stderr and the result to stdout, so `factorize N > result.txt` keeps only the result. Ctrl-C cancels a run.

## Implemented Methods

Every method returns the complete prime factorization: it splits the number, tests each part for primality, and repeats on the composite parts.

### Auto
- Divides out primes below 10,000, then uses Pollard-Brent, then the quadratic sieve for what is left
- The best choice when you just want the factors

### 1. Trial Division
- Basic factorization method testing divisibility up to the square root
- Suitable for small numbers and educational purposes
- Demonstrates the fundamental concepts of factorization

### 2. Fermat's Method
- Based on the representation of odd numbers as a difference of squares
- Efficient for numbers that are products of two factors close to each other

### 3. Pollard's Rho Algorithm
- Probabilistic factorization method, effective for numbers with small prime factors
- Two variants: Floyd's cycle finding, and Brent's, which runs several walks in parallel threads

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

Balanced semiprimes (two primes of equal size, from [`bench/numbers.txt`](bench/numbers.txt)), on an Intel Core i5-4670K (Haswell, 4 cores, 3.4 GHz) under Windows 11, release build, 4 threads. Times are averages of 3 runs for 40–70 digits and single runs for 75 and 80 digits.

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

How each step changed the total time, measured with the same harness on the same machine (each row is one or a few commits; all raw runs are in [`bench/results.csv`](bench/results.csv)). The original version was only measured up to 55 digits, as larger inputs took too long.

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

### Tuning options

The quadratic sieve chooses its parameters from a table by the size of n. These `factorize` options override them, mainly for experiments:

| Option | Meaning |
|---|---|
| `--fb N` | factor base size |
| `--sieve-range M` | sieve half-width M |
| `--lp N` | large prime bound as a multiple of the largest factor base prime (1 = off) |
| `-k`, `--multiplier K` | Knuth–Schroeppel multiplier (default: chosen automatically, 1 = none) |
| `--slack BITS` | sieve threshold slack in bits |
| `--no-reduce` | skip structured Gaussian elimination |

### Benchmarking

[`bench/run_bench.py`](bench/run_bench.py) runs `factorize -m qs` on the numbers in `bench/numbers.txt`, checks the factors and appends the timings to `bench/results.csv`:

```bash
cargo build --release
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
```bash
cargo build --release    # target/release/factorize and target/release/factorize-gui
cargo test --release
```

On Linux the desktop app needs the usual X11/Wayland development packages, e.g. on Debian/Ubuntu:
```bash
sudo apt-get install libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev libxkbcommon-dev libgl1-mesa-dev
```

### Releases

Pushing a version tag builds both programs for every platform and publishes them as a GitHub Release ([`.github/workflows/release.yml`](.github/workflows/release.yml)):
```bash
git tag v1.0.0
git push origin v1.0.0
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
core/                   the factorization library, shared by both programs
├── src/trial.rs        trial division
├── src/fermat.rs       Fermat's method
├── src/rho.rs          Pollard's rho (Floyd, and parallel Brent)
├── src/qs/             self-initialising quadratic sieve
│   ├── params.rs       parameter table, multiplier, factor base
│   ├── sieve.rs        polynomials, sieving, trial division of candidates
│   ├── linalg.rs       structured and dense Gaussian elimination, square root
│   └── arith.rs        number theory helpers
└── tests/              tests of every method
cli/                    factorize, the command-line tool
gui/                    factorize-gui, the desktop app
bench/                  benchmark numbers, runner and results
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
