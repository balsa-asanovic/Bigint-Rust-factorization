//! `factorize-gui`: desktop front end for the factorization library.

// No console window behind the app on Windows (release builds)
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use eframe::egui;
use factorization::{factorize, Error, Method, Observer, Options, Progress};
use num_bigint::BigUint;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("Integer factorization")
            .with_inner_size([620.0, 560.0])
            .with_min_inner_size([420.0, 380.0]),
        ..Default::default()
    };
    eframe::run_native("Integer factorization", options, Box::new(|_cc| Ok(Box::new(App::default()))))
}

/// State a running factorization shares with the UI. The worker thread
/// writes progress and log lines; the UI reads them each frame.
struct Shared {
    progress: Mutex<Option<Progress>>,
    /// When the current stage started, for the time remaining estimate
    stage_start: Mutex<Instant>,
    logs: Mutex<Vec<String>>,
    cancel: AtomicBool,
    ctx: egui::Context,
}

impl Observer for Shared {
    fn progress(&self, p: &Progress) {
        let mut current = self.progress.lock().unwrap();
        if current.as_ref().map_or(true, |c| c.stage != p.stage) {
            *self.stage_start.lock().unwrap() = Instant::now();
        }
        *current = Some(p.clone());
        self.ctx.request_repaint();
    }
    fn log(&self, message: &str) {
        self.logs.lock().unwrap().push(message.to_string());
    }
    fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

struct Run {
    shared: Arc<Shared>,
    n: BigUint,
    method: Method,
    start: Instant,
    handle: Option<JoinHandle<Result<Vec<BigUint>, Error>>>,
}

/// A finished run
struct Outcome {
    n: BigUint,
    method: Method,
    result: Result<Vec<BigUint>, Error>,
    elapsed: Duration,
    logs: Vec<String>,
}

struct App {
    input: String,
    method: Method,
    threads: usize,
    max_threads: usize,
    run: Option<Run>,
    outcome: Option<Outcome>,
}

impl Default for App {
    fn default() -> Self {
        let max_threads = std::thread::available_parallelism().map_or(1, |t| t.get());
        App {
            input: "1376829625845551753637333535739511306397".into(),
            method: Method::Auto,
            threads: max_threads,
            max_threads,
            run: None,
            outcome: None,
        }
    }
}

/// The input as a number: digits, with spaces, commas and underscores ignored
fn parse_number(s: &str) -> Result<BigUint, String> {
    let digits: String = s.chars().filter(|c| !matches!(c, ' ' | ',' | '_' | '\n' | '\r' | '\t')).collect();
    if digits.is_empty() {
        return Err("Enter a whole number".into());
    }
    if !digits.chars().all(|c| c.is_ascii_digit()) {
        return Err("Only digits are allowed".into());
    }
    let n: BigUint = digits.parse().unwrap();
    if n < BigUint::from(2u32) {
        return Err("Enter a number of at least 2".into());
    }
    Ok(n)
}

/// "2^3 × 3 × 7" style product of sorted prime factors
fn format_product(factors: &[BigUint]) -> String {
    let mut parts = Vec::new();
    let mut i = 0;
    while i < factors.len() {
        let j = i + factors[i..].iter().take_while(|f| **f == factors[i]).count();
        parts.push(if j - i > 1 { format!("{}^{}", factors[i], j - i) } else { factors[i].to_string() });
        i = j;
    }
    parts.join(" × ")
}

fn format_duration(d: Duration) -> String {
    let s = d.as_secs_f64();
    if s < 1.0 {
        format!("{:.0} ms", s * 1000.0)
    } else if s < 60.0 {
        format!("{:.1} s", s)
    } else if s < 3600.0 {
        format!("{}:{:02} min", (s / 60.0) as u64, (s % 60.0) as u64)
    } else if s < 86400.0 * 365.0 {
        format!("{}:{:02} h", (s / 3600.0) as u64, ((s % 3600.0) / 60.0) as u64)
    } else {
        format!("{:.1e} years", s / (86400.0 * 365.25))
    }
}

impl App {
    fn start(&mut self, n: BigUint, ctx: &egui::Context) {
        let shared = Arc::new(Shared {
            progress: Mutex::new(None),
            stage_start: Mutex::new(Instant::now()),
            logs: Mutex::new(Vec::new()),
            cancel: AtomicBool::new(false),
            ctx: ctx.clone(),
        });
        let mut options = Options::default();
        options.threads = self.threads;
        let (worker_shared, worker_n, method) = (shared.clone(), n.clone(), self.method);
        let handle = std::thread::spawn(move || {
            let result = factorize(&worker_n, method, &options, worker_shared.as_ref());
            worker_shared.ctx.request_repaint();
            result
        });
        self.outcome = None;
        self.run = Some(Run { shared, n, method, start: Instant::now(), handle: Some(handle) });
    }

    /// Collects the result once the worker thread is done
    fn poll(&mut self) {
        let finished = self.run.as_ref().is_some_and(|r| r.handle.as_ref().is_some_and(|h| h.is_finished()));
        if finished {
            let mut run = self.run.take().unwrap();
            let result = run.handle.take().unwrap().join().unwrap_or_else(|_| Err(Error::Failed("the worker thread crashed".into())));
            let logs = std::mem::take(&mut *run.shared.logs.lock().unwrap());
            self.outcome = Some(Outcome { n: run.n, method: run.method, result, elapsed: run.start.elapsed(), logs });
        }
    }

    fn input_ui(&mut self, ui: &mut egui::Ui, running: bool) -> Option<BigUint> {
        ui.label("Number to factor");
        ui.add_enabled(
            !running,
            egui::TextEdit::multiline(&mut self.input)
                .desired_rows(2)
                .desired_width(f32::INFINITY)
                .font(egui::TextStyle::Monospace)
                .hint_text("e.g. 1000000016000000063"),
        );
        let parsed = parse_number(&self.input);
        match &parsed {
            Ok(n) => ui.weak(format!("{} digits", n.to_string().len())),
            Err(e) => ui.colored_label(ui.visuals().warn_fg_color, e),
        };
        ui.add_space(6.0);

        ui.add_enabled_ui(!running, |ui| {
            egui::Grid::new("settings").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                ui.label("Method");
                egui::ComboBox::from_id_salt("method").selected_text(self.method.name()).width(220.0).show_ui(ui, |ui| {
                    for m in Method::ALL {
                        ui.selectable_value(&mut self.method, m, m.name()).on_hover_text(m.description());
                    }
                });
                ui.end_row();
                ui.label("");
                ui.weak(self.method.description());
                ui.end_row();
                ui.label("Threads");
                ui.add(egui::Slider::new(&mut self.threads, 1..=self.max_threads));
                ui.end_row();
            });
        });
        parsed.ok()
    }

    fn progress_ui(&self, ui: &mut egui::Ui, run: &Run) {
        let progress = run.shared.progress.lock().unwrap().clone();
        let stage_elapsed = run.shared.stage_start.lock().unwrap().elapsed();
        let elapsed = run.start.elapsed();
        match progress {
            Some(p) => {
                ui.label(&p.stage);
                match p.fraction() {
                    Some(f) => {
                        // Time remaining from this stage's average rate so far
                        let remaining = (f > 0.005).then(|| stage_elapsed.mul_f64((1.0 - f) / f));
                        let text = match remaining {
                            Some(r) => format!("{:.0}%  ·  about {} left", f * 100.0, format_duration(r)),
                            None => format!("{:.0}%", f * 100.0),
                        };
                        ui.add(egui::ProgressBar::new(f as f32).text(text).animate(true));
                    }
                    None => {
                        ui.horizontal(|ui| {
                            ui.spinner();
                            ui.label(format!("{} iterations · the time needed can't be known in advance", p.done as u64));
                        });
                    }
                }
            }
            None => {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label("Starting…");
                });
            }
        }
        ui.weak(format!("Elapsed: {}", format_duration(elapsed)));
    }

    fn outcome_ui(ui: &mut egui::Ui, outcome: &Outcome) {
        match &outcome.result {
            Ok(factors) => {
                let product = if factors.len() == 1 { format!("{} is prime", factors[0]) } else { format_product(factors) };
                ui.horizontal(|ui| {
                    ui.strong("Result");
                    if ui.small_button("Copy").on_hover_text("Copy the factors").clicked() {
                        let list = factors.iter().map(|f| f.to_string()).collect::<Vec<_>>().join(", ");
                        ui.ctx().copy_text(list);
                    }
                });
                ui.add(egui::Label::new(egui::RichText::new(format!("{} =", outcome.n)).monospace()).wrap());
                ui.add(egui::Label::new(egui::RichText::new(product).monospace().strong()).wrap());
                ui.weak(format!("{} prime factor{} · {} · {}", factors.len(), if factors.len() == 1 { "" } else { "s" }, outcome.method.name(), format_duration(outcome.elapsed)));
                if factors.len() > 1 {
                    egui::CollapsingHeader::new("Factors").default_open(false).show(ui, |ui| {
                        for f in factors {
                            ui.add(egui::Label::new(egui::RichText::new(f.to_string()).monospace()).wrap());
                        }
                    });
                }
            }
            Err(Error::Cancelled) => {
                ui.label(format!("Cancelled after {}", format_duration(outcome.elapsed)));
            }
            Err(e) => {
                ui.colored_label(ui.visuals().error_fg_color, e.to_string());
            }
        }
        if !outcome.logs.is_empty() {
            egui::CollapsingHeader::new("Details").default_open(false).show(ui, |ui| {
                for line in &outcome.logs {
                    ui.add(egui::Label::new(egui::RichText::new(line).monospace().small()).wrap());
                }
            });
        }
    }
}

impl eframe::App for App {
    fn ui(&mut self, root: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = root.ctx().clone();
        let ctx = &ctx;
        self.poll();
        let running = self.run.is_some();
        if running {
            // Keep the elapsed time and remaining time ticking
            ctx.request_repaint_after(Duration::from_millis(200));
        }

        egui::CentralPanel::default().show(root, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                ui.heading("Integer factorization");
                ui.add_space(8.0);
                let parsed = self.input_ui(ui, running);
                ui.add_space(8.0);

                ui.horizontal(|ui| {
                    if running {
                        let cancelling = self.run.as_ref().unwrap().shared.cancel.load(Ordering::Relaxed);
                        if ui.add_enabled(!cancelling, egui::Button::new(if cancelling { "Cancelling…" } else { "Cancel" })).clicked() {
                            self.run.as_ref().unwrap().shared.cancel.store(true, Ordering::Relaxed);
                        }
                    } else {
                        let go = ui.add_enabled(parsed.is_some(), egui::Button::new("Factor")).clicked()
                            || (parsed.is_some() && ui.input(|i| i.key_pressed(egui::Key::Enter) && i.modifiers.command));
                        if go {
                            self.start(parsed.clone().unwrap(), ctx);
                        }
                        ui.weak("Ctrl+Enter");
                    }
                });
                ui.add_space(8.0);
                ui.separator();
                ui.add_space(4.0);

                if let Some(run) = &self.run {
                    self.progress_ui(ui, run);
                } else if let Some(outcome) = &self.outcome {
                    Self::outcome_ui(ui, outcome);
                }
            });
        });
    }

    fn on_exit(&mut self, _gl: Option<&eframe::glow::Context>) {
        // Stop a running factorization so the process can exit
        if let Some(run) = &self.run {
            run.shared.cancel.store(true, Ordering::Relaxed);
        }
    }
}
