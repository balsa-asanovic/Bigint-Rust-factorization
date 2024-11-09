# Big Number Factorization in Rust

This repository contains the practical implementations of various integer factorization methods as part of my master's thesis on Big Number Factorization. The implementations serve as empirical validation for the theoretical frameworks discussed in the academic paper.

## Implemented Methods

### 1. Trial Division
- Basic factorization method testing divisibility up to square root
- Suitable for small numbers and educational purposes
- Implementation demonstrates fundamental concepts of factorization

### 2. Fermat's Method
- Based on the representation of odd numbers as difference of squares
- Efficient for numbers that are products of two factors close to each other
- Includes optimizations for faster convergence

### 3. Pollard's Rho Algorithm
- Probabilistic factorization method
- Particularly effective for numbers with small prime factors
- Uses Floyd's cycle-finding algorithm
- Implementation includes various optimization techniques

### 4. Quadratic Sieve
- Advanced factorization method
- Suitable for numbers up to 100+ digits
- Implements the following components:
  - Polynomial selection
  - Sieving process
  - Linear algebra over GF(2)
  - Square root computation

## Getting Started

### Prerequisites
```bash
# Install Rust (if not already installed)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

### Building the Project
```bash
cargo build --release
```

## Usage Examples

```rust
// Example code will be provided for each method
use factorization::*;

// Trial Division
let factors = trial_division::factorize(12345);

// Fermat's Method
let factors = fermat::factorize(5959);

// Pollard's Rho
let factors = pollard_rho::factorize(2465723);

// Quadratic Sieve
let factors = quadratic_sieve::factorize(big_number);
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
src/
├── trialDivision/
├── fermatsFactorization/
├── pollardRho/
└── quadraticSieve/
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