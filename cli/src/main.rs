//! `factorize`: command-line front end for the factorization library.
//!
//! With a number it factors it and prints the result; without one it opens
//! an interactive terminal UI (see `tui.rs`).

mod tui;

use clap::Parser;
use factorization::{factorize, Error, Method, Observer, Options, Progress, QsOptions};
use indicatif::{ProgressBar, ProgressStyle};
use num_bigint::BigUint;
use std::process::ExitCode;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Factor an integer into primes. Run without a number for the interactive screen.
#[derive(Parser)]
#[command(version, about, after_help = METHODS_HELP)]
struct Args {
    /// The number to factor (digits; spaces, commas and underscores are ignored).
    /// Leave it out to open the interactive screen.
    number: Option<String>,

    /// Factorization method
    #[arg(short, long, default_value = "auto", value_parser = parse_method)]
    method: Method,

    /// Threads for Pollard-Brent and the quadratic sieve [default: all CPUs]
    #[arg(short, long)]
    threads: Option<usize>,

    /// Print details as the run goes (sieve parameters, timings)
    #[arg(short, long)]
    verbose: bool,

    /// No progress bar
    #[arg(short, long)]
    quiet: bool,

    /// Don't use AVX2 even if the CPU has it
    #[arg(long)]
    no_simd: bool,

    /// Quadratic sieve: number of factor base primes
    #[arg(long, value_name = "N", help_heading = "Quadratic sieve tuning")]
    fb: Option<usize>,

    /// Quadratic sieve: sieve half-width M
    #[arg(long, value_name = "M", help_heading = "Quadratic sieve tuning")]
    sieve_range: Option<i64>,

    /// Quadratic sieve: large prime bound as a multiple of the largest factor base prime (1 = off)
    #[arg(long, value_name = "N", help_heading = "Quadratic sieve tuning")]
    lp: Option<u64>,

    /// Quadratic sieve: Knuth-Schroeppel multiplier (1 = none)
    #[arg(short = 'k', long, value_name = "K", help_heading = "Quadratic sieve tuning")]
    multiplier: Option<u64>,

    /// Quadratic sieve: threshold slack in bits
    #[arg(long, value_name = "BITS", help_heading = "Quadratic sieve tuning")]
    slack: Option<u64>,

    /// Quadratic sieve: skip structured Gaussian elimination
    #[arg(long, help_heading = "Quadratic sieve tuning")]
    no_reduce: bool,
}

const METHODS_HELP: &str = "Methods:
  auto    small primes by trial division, then Pollard-Brent, then the quadratic sieve
  trial   trial division: only practical for small factors
  fermat  Fermat's method: fast when the two factors are close
  rho     Pollard's rho with Floyd's cycle finding
  brent   Pollard's rho with Brent's cycle finding, in parallel threads
  qs      self-initialising quadratic sieve, for hard numbers of ~20-90 digits

Examples:
  factorize                      (interactive screen)
  factorize 1000000016000000063
  factorize -m qs 1376829625845551753637333535739511306397";

fn parse_method(s: &str) -> Result<Method, String> {
    s.parse()
}

fn parse_number(s: &str) -> Result<BigUint, String> {
    let digits: String = s.chars().filter(|c| !matches!(c, ' ' | ',' | '_')).collect();
    if digits.is_empty() || !digits.chars().all(|c| c.is_ascii_digit()) {
        return Err(format!("'{}' is not a positive whole number", s));
    }
    Ok(digits.parse().expect("digits only"))
}

/// Progress bar on stderr. Determinate stages show percent and time remaining;
/// stages whose length can't be known (Fermat, Pollard's rho) show a spinner
/// with the iteration count.
struct Cli {
    bar: ProgressBar,
    verbose: bool,
    cancel: AtomicBool,
    /// Stage currently on the bar, to reset the bar's timer when it changes
    stage: Mutex<String>,
}

/// Determinate progress is shown in steps of 1/SCALE
const SCALE: u64 = 10_000;

impl Observer for Cli {
    fn progress(&self, p: &Progress) {
        let mut stage = self.stage.lock().unwrap();
        let fraction = p.fraction();
        if *stage != p.stage {
            *stage = p.stage.clone();
            let style = match fraction {
                Some(_) => ProgressStyle::with_template("{spinner} {msg:<40} [{bar:30}] {percent:>3}%  {elapsed_precise} elapsed, ~{eta_precise} left")
                    .unwrap()
                    .progress_chars("=> "),
                None => ProgressStyle::with_template("{spinner} {msg:<40} {elapsed_precise} elapsed").unwrap(),
            };
            self.bar.set_style(style);
            self.bar.set_length(SCALE);
            self.bar.reset();
            self.bar.set_message(p.stage.clone());
        }
        match fraction {
            Some(f) => self.bar.set_position((f * SCALE as f64) as u64),
            None => self.bar.set_message(format!("{}: {} iterations", p.stage, p.done as u64)),
        }
    }

    fn log(&self, message: &str) {
        if self.verbose {
            self.bar.suspend(|| eprintln!("{}", message));
        }
    }

    fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

static CLI: std::sync::OnceLock<Cli> = std::sync::OnceLock::new();

fn main() -> ExitCode {
    let args = Args::parse();
    let Some(number) = args.number.as_deref() else {
        return interactive(&args);
    };
    let n = match parse_number(number) {
        Ok(n) => n,
        Err(e) => {
            eprintln!("error: {}", e);
            return ExitCode::from(2);
        }
    };

    let options = options_from(&args);

    let bar = if args.quiet { ProgressBar::hidden() } else { ProgressBar::new_spinner() };
    bar.enable_steady_tick(Duration::from_millis(120));
    let cli = CLI.get_or_init(|| Cli { bar, verbose: args.verbose, cancel: AtomicBool::new(false), stage: Mutex::new(String::new()) });
    // Ctrl-C asks the run to stop instead of killing the process
    let _ = ctrlc::set_handler(|| {
        if let Some(cli) = CLI.get() {
            cli.cancel.store(true, Ordering::Relaxed);
        }
    });

    cli.log(&format!("Factoring {} ({} digits) with {}", n, n.to_string().len(), args.method.name()));
    let start = Instant::now();
    let result = factorize(&n, args.method, &options, cli);
    let elapsed = start.elapsed();
    cli.bar.finish_and_clear();

    match result {
        Ok(factors) => {
            println!("{} = {}", n, format_product(&factors, &n));
            println!(
                "Factors: {}",
                factors.iter().map(|f| f.to_string()).collect::<Vec<_>>().join(", ")
            );
            println!("Time: {:.3} s ({})", elapsed.as_secs_f64(), args.method.name());
            ExitCode::SUCCESS
        }
        Err(Error::Cancelled) => {
            eprintln!("Cancelled after {:.1} s", elapsed.as_secs_f64());
            ExitCode::from(130)
        }
        Err(e) => {
            eprintln!("error: {}", e);
            ExitCode::FAILURE
        }
    }
}

/// Library options from the command-line flags
fn options_from(args: &Args) -> Options {
    if args.no_simd {
        factorization::set_simd(false);
    }
    let mut options = Options::default();
    if let Some(t) = args.threads {
        options.threads = t.max(1);
    }
    options.qs = QsOptions {
        factor_base_size: args.fb,
        sieve_range: args.sieve_range,
        lp_multiplier: args.lp,
        multiplier: args.multiplier,
        slack: args.slack,
        no_reduce: args.no_reduce,
    };
    options
}

/// The interactive screen, when there is a terminal to show it in
fn interactive(args: &Args) -> ExitCode {
    use std::io::IsTerminal;
    if !std::io::stdout().is_terminal() || !std::io::stdin().is_terminal() {
        eprintln!("error: no number given (run in a terminal without arguments for the interactive screen; see --help)");
        return ExitCode::from(2);
    }
    match tui::run(options_from(args)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {}", e);
            ExitCode::FAILURE
        }
    }
}

/// "2^3 * 3 * 7" style product of sorted prime factors
fn format_product(factors: &[BigUint], n: &BigUint) -> String {
    if factors.is_empty() {
        return n.to_string(); // n = 1
    }
    let mut parts = Vec::new();
    let mut i = 0;
    while i < factors.len() {
        let mut j = i;
        while j < factors.len() && factors[j] == factors[i] {
            j += 1;
        }
        parts.push(if j - i > 1 { format!("{}^{}", factors[i], j - i) } else { factors[i].to_string() });
        i = j;
    }
    let product = parts.join(" * ");
    if factors.len() == 1 {
        format!("{} (prime)", product)
    } else {
        product
    }
}
