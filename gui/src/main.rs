//! `factorize-gui`: desktop front end for the factorization library.
//!
//! Styled after the terminal UI of `factorize`: dark background, one cyan
//! accent, monospace text, rounded panels with their titles in the border,
//! and the same keyboard shortcuts.

// No console window behind the app on Windows (release builds)
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use eframe::egui::{self, Align2, Color32, CornerRadius, FontFamily, FontId, Key, Margin, RichText, Stroke, TextFormat, TextStyle};
use eframe::epaint::text::LayoutJob;
use factorization::{factorize, Error, Method, Observer, Options, Progress};
use num_bigint::BigUint;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

// Colours of the terminal UI
const BG: Color32 = Color32::from_rgb(14, 15, 20);
const PANEL_BG: Color32 = Color32::from_rgb(18, 19, 26);
const ACCENT: Color32 = Color32::from_rgb(0, 200, 230);
const TEXT: Color32 = Color32::from_rgb(220, 222, 228);
const DIM: Color32 = Color32::from_rgb(110, 112, 124);
const BORDER: Color32 = Color32::from_rgb(70, 72, 84);
const GOOD: Color32 = Color32::from_rgb(80, 220, 120);
const WARN: Color32 = Color32::from_rgb(240, 200, 60);
const BAD: Color32 = Color32::from_rgb(240, 90, 90);
const GAUGE_BG: Color32 = Color32::from_rgb(30, 30, 40);

/// "factorize" in box-drawing letters, as in the terminal UI
const BANNER: [&str; 3] = [
    "┏━╸┏━┓┏━╸╺┳╸┏━┓┏━┓╻╺━┓┏━╸",
    "┣╸ ┣━┫┃   ┃ ┃ ┃┣┳┛┃┏━┛┣╸ ",
    "╹  ╹ ╹┗━╸ ╹ ┗━┛╹┗╸╹┗━╸┗━╸",
];
const LETTER_STARTS: [usize; 9] = [0, 3, 6, 9, 12, 15, 18, 19, 22];
const GRADIENT: [Color32; 9] = [
    Color32::from_rgb(0, 200, 255),
    Color32::from_rgb(0, 175, 255),
    Color32::from_rgb(40, 150, 255),
    Color32::from_rgb(80, 130, 255),
    Color32::from_rgb(120, 110, 255),
    Color32::from_rgb(150, 95, 250),
    Color32::from_rgb(180, 85, 240),
    Color32::from_rgb(200, 80, 230),
    Color32::from_rgb(220, 75, 215),
];

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("factorize")
            .with_inner_size([900.0, 760.0])
            .with_min_inner_size([560.0, 520.0]),
        ..Default::default()
    };
    eframe::run_native(
        "factorize",
        options,
        Box::new(|cc| {
            apply_theme(&cc.egui_ctx);
            Ok(Box::new(App::default()))
        }),
    )
}

/// Dark theme, cyan accent, monospace text everywhere
fn apply_theme(ctx: &egui::Context) {
    let mut visuals = egui::Visuals::dark();
    visuals.panel_fill = BG;
    visuals.window_fill = PANEL_BG;
    visuals.extreme_bg_color = PANEL_BG;
    visuals.override_text_color = Some(TEXT);
    visuals.selection.bg_fill = ACCENT.linear_multiply(0.35);
    visuals.selection.stroke = Stroke::new(1.0, ACCENT);
    visuals.hyperlink_color = ACCENT;
    visuals.text_cursor.stroke = Stroke::new(2.0, ACCENT);
    for w in [&mut visuals.widgets.inactive, &mut visuals.widgets.hovered, &mut visuals.widgets.active] {
        w.corner_radius = CornerRadius::same(6);
    }
    visuals.widgets.inactive.weak_bg_fill = PANEL_BG;
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, BORDER);
    visuals.widgets.hovered.weak_bg_fill = Color32::from_rgb(28, 30, 40);
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0, ACCENT);
    visuals.widgets.active.weak_bg_fill = ACCENT.linear_multiply(0.25);
    visuals.widgets.active.bg_stroke = Stroke::new(1.0, ACCENT);
    ctx.set_visuals(visuals);
    ctx.all_styles_mut(|style| {
        for (text_style, size) in [
            (TextStyle::Body, 14.0),
            (TextStyle::Button, 14.0),
            (TextStyle::Monospace, 14.0),
            (TextStyle::Small, 12.0),
            (TextStyle::Heading, 18.0),
        ] {
            style.text_styles.insert(text_style, FontId::new(size, FontFamily::Monospace));
        }
        style.spacing.item_spacing = egui::vec2(8.0, 6.0);
    });
}

/// State a running factorization shares with the UI. The worker thread
/// writes progress; the UI reads it each frame.
struct Shared {
    progress: Mutex<Option<Progress>>,
    /// When the current stage started, for the time remaining estimate
    stage_start: Mutex<Instant>,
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
}

struct App {
    input: String,
    method: Method,
    threads: usize,
    max_threads: usize,
    run: Option<Run>,
    history: Vec<Outcome>,
}

impl Default for App {
    fn default() -> Self {
        let max_threads = std::thread::available_parallelism().map_or(1, |t| t.get());
        App { input: String::new(), method: Method::Auto, threads: max_threads, max_threads, run: None, history: Vec::new() }
    }
}

/// The input as a number: digits, with spaces, commas and underscores ignored
fn parse_number(s: &str) -> Result<BigUint, String> {
    let digits: String = s.chars().filter(|c| !matches!(c, ' ' | ',' | '_')).collect();
    if digits.is_empty() {
        return Err("Enter a number of at least 2".into());
    }
    if !digits.chars().all(|c| c.is_ascii_digit()) {
        return Err("only digits are allowed".into());
    }
    let n: BigUint = digits.parse().unwrap();
    if n < BigUint::from(2u32) {
        return Err("Enter a number of at least 2".into());
    }
    Ok(n)
}

/// Prime factors grouped as powers: ["2^3", "3", "7"]
fn product_parts(factors: &[BigUint]) -> Vec<String> {
    let mut parts = Vec::new();
    let mut i = 0;
    while i < factors.len() {
        let j = i + factors[i..].iter().take_while(|f| **f == factors[i]).count();
        parts.push(if j - i > 1 { format!("{}^{}", factors[i], j - i) } else { factors[i].to_string() });
        i = j;
    }
    parts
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

/// A rounded panel with its title set into the top border, like a ratatui
/// block. `note` is drawn into the bottom border on the right.
fn panel<R>(ui: &mut egui::Ui, title: &str, border: Color32, note: Option<RichText>, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let inner = egui::Frame::new()
        .fill(PANEL_BG)
        .stroke(Stroke::new(1.0, border))
        .corner_radius(CornerRadius::same(8))
        .inner_margin(Margin { left: 14, right: 14, top: 14, bottom: 12 })
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            add(ui)
        });
    let rect = inner.response.rect;
    let painter = ui.painter();
    let border_label = |text: RichText, pos: egui::Pos2, align: Align2| {
        let galley = egui::WidgetText::from(text).into_galley(ui, Some(egui::TextWrapMode::Extend), f32::INFINITY, TextStyle::Body);
        let r = align.anchor_size(pos, galley.size());
        painter.rect_filled(r.expand2(egui::vec2(5.0, 0.0)), 0.0, PANEL_BG);
        painter.galley(r.min, galley, TEXT);
    };
    border_label(RichText::new(title).strong().color(TEXT), rect.left_top() + egui::vec2(16.0, 0.0), Align2::LEFT_CENTER);
    if let Some(note) = note {
        border_label(note, rect.right_bottom() - egui::vec2(16.0, 0.0), Align2::RIGHT_CENTER);
    }
    inner.inner
}

/// Right-click menu for the number field: Cut, Copy, Paste, Select all,
/// Clear. egui text fields have no menu of their own; keyboard shortcuts
/// work without one because the OS delivers them as events.
fn number_menu(response: &egui::Response, input: &mut String) {
    let id = response.id;
    response.context_menu(|ui| {
        let ctx = ui.ctx().clone();
        let mut state = egui::text_edit::TextEditState::load(&ctx, id).unwrap_or_default();
        // The input is ASCII, so character indices are byte indices
        let selection = state
            .cursor
            .char_range()
            .map(|r| r.as_sorted_char_range())
            .map(|r| r.start.0.min(input.len())..r.end.0.min(input.len()));
        let selected = selection.clone().filter(|r| !r.is_empty());
        let cursor = selection.map_or(input.len(), |r| r.end);
        let place_cursor = |state: &mut egui::text_edit::TextEditState, at: usize| {
            state.cursor.set_char_range(Some(egui::text::CCursorRange::one(egui::text::CCursor::new(at))));
        };

        if ui.add_enabled(selected.is_some(), egui::Button::new("Cut")).clicked() {
            let r = selected.clone().unwrap();
            ctx.copy_text(input[r.clone()].to_string());
            input.replace_range(r.clone(), "");
            place_cursor(&mut state, r.start);
            ui.close();
        }
        if ui.add_enabled(!input.is_empty(), egui::Button::new(if selected.is_some() { "Copy" } else { "Copy all" })).clicked() {
            ctx.copy_text(selected.clone().map_or(input.clone(), |r| input[r].to_string()));
            ui.close();
        }
        if ui.button("Paste").clicked() {
            // egui can't read the clipboard on request, so ask the OS directly
            if let Ok(text) = arboard::Clipboard::new().and_then(|mut c| c.get_text()) {
                let text: String = text.chars().filter(|c| c.is_ascii_digit() || matches!(c, ' ' | ',' | '_')).collect();
                let r = selected.clone().unwrap_or(cursor..cursor);
                input.replace_range(r.clone(), &text);
                place_cursor(&mut state, r.start + text.len());
            }
            ui.close();
        }
        ui.separator();
        if ui.add_enabled(!input.is_empty(), egui::Button::new("Select all")).clicked() {
            state.cursor.set_char_range(Some(egui::text::CCursorRange::two(egui::text::CCursor::new(0), egui::text::CCursor::new(input.len()))));
            ui.close();
        }
        if ui.add_enabled(!input.is_empty(), egui::Button::new("Clear")).clicked() {
            input.clear();
            place_cursor(&mut state, 0);
            ui.close();
        }
        state.store(&ctx, id);
        ctx.memory_mut(|m| m.request_focus(id));
    });
}

/// Right-click menu for a result: copy the factors, the number or the product
fn result_menu(response: &egui::Response, o: &Outcome) {
    response.context_menu(|ui| {
        if let Ok(factors) = &o.result {
            if ui.button("Copy factors").clicked() {
                ui.ctx().copy_text(factors.iter().map(|f| f.to_string()).collect::<Vec<_>>().join(", "));
                ui.close();
            }
            if ui.button("Copy as product").clicked() {
                ui.ctx().copy_text(format!("{} = {}", o.n, product_parts(factors).join(" * ")));
                ui.close();
            }
        }
        if ui.button("Copy number").clicked() {
            ui.ctx().copy_text(o.n.to_string());
            ui.close();
        }
    });
}

impl App {
    fn method_index(&self) -> usize {
        Method::ALL.iter().position(|&m| m == self.method).unwrap_or(0)
    }

    fn start(&mut self, ctx: &egui::Context) {
        if self.run.is_some() {
            return;
        }
        let Ok(n) = parse_number(&self.input) else { return };
        let shared = Arc::new(Shared {
            progress: Mutex::new(None),
            stage_start: Mutex::new(Instant::now()),
            cancel: AtomicBool::new(false),
            ctx: ctx.clone(),
        });
        let mut options = Options::default();
        options.threads = self.threads;
        let (worker, worker_n, method) = (shared.clone(), n.clone(), self.method);
        let handle = std::thread::spawn(move || {
            let result = factorize(&worker_n, method, &options, worker.as_ref());
            worker.ctx.request_repaint();
            result
        });
        self.run = Some(Run { shared, n, method, start: Instant::now(), handle: Some(handle) });
    }

    /// Moves a finished run into the history
    fn poll(&mut self) {
        let finished = self.run.as_ref().is_some_and(|r| r.handle.as_ref().is_some_and(|h| h.is_finished()));
        if finished {
            let mut run = self.run.take().unwrap();
            let result = run.handle.take().unwrap().join().unwrap_or_else(|_| Err(Error::Failed("the worker thread crashed".into())));
            self.history.push(Outcome { n: run.n, method: run.method, result, elapsed: run.start.elapsed() });
        }
    }

    /// The terminal UI's shortcuts: Enter, Esc, Up/Down, +/-
    fn handle_keys(&mut self, ctx: &egui::Context) {
        let running = self.run.is_some();
        let (enter, esc, up, down, plus, minus) = ctx.input_mut(|i| {
            let typed = |s: &str| i.events.iter().any(|e| matches!(e, egui::Event::Text(t) if t == s));
            let plus = typed("+");
            let minus = typed("-");
            (
                i.consume_key(egui::Modifiers::NONE, Key::Enter),
                i.consume_key(egui::Modifiers::NONE, Key::Escape),
                i.consume_key(egui::Modifiers::NONE, Key::ArrowUp),
                i.consume_key(egui::Modifiers::NONE, Key::ArrowDown),
                plus,
                minus,
            )
        });
        if enter {
            self.start(ctx);
        }
        if esc {
            match &self.run {
                Some(run) => run.shared.cancel.store(true, Ordering::Relaxed),
                None => self.input.clear(),
            }
        }
        if !running {
            let n = Method::ALL.len();
            if up {
                self.method = Method::ALL[(self.method_index() + n - 1) % n];
            }
            if down {
                self.method = Method::ALL[(self.method_index() + 1) % n];
            }
        }
        if plus {
            self.threads = (self.threads + 1).min(self.max_threads);
        }
        if minus {
            self.threads = self.threads.saturating_sub(1).max(1);
        }
    }

    fn banner_ui(ui: &mut egui::Ui) {
        let font = FontId::new(16.0, FontFamily::Monospace);
        let mut job = LayoutJob::default();
        for (row, line) in BANNER.iter().enumerate() {
            let chars: Vec<char> = line.chars().collect();
            for k in 0..LETTER_STARTS.len() {
                let end = LETTER_STARTS.get(k + 1).copied().unwrap_or(chars.len());
                let s: String = chars[LETTER_STARTS[k]..end].iter().collect();
                job.append(&s, 0.0, TextFormat { font_id: font.clone(), color: GRADIENT[k], line_height: Some(17.0), ..Default::default() });
            }
            if row + 1 < BANNER.len() {
                job.append("\n", 0.0, TextFormat { font_id: font.clone(), ..Default::default() });
            }
        }
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            ui.label(job);
        });
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            ui.label(RichText::new("Integer factorization").strong());
            ui.label(RichText::new(format!("·  trial division, Fermat, Pollard's rho, quadratic sieve  ·  v{}", env!("CARGO_PKG_VERSION"))).color(DIM));
        });
    }

    fn input_ui(&mut self, ui: &mut egui::Ui) {
        let running = self.run.is_some();
        let parsed = parse_number(&self.input);
        let (border, note) = match &parsed {
            _ if running => (BORDER, None),
            _ if self.input.is_empty() => (ACCENT, Some(RichText::new("type or paste a number").color(DIM))),
            Ok(n) => (ACCENT, Some(RichText::new(format!("{} digits", n.to_string().len())).color(DIM))),
            Err(e) => (BAD, Some(RichText::new(e.as_str()).color(BAD))),
        };
        panel(ui, "Number", border, note, |ui| {
            let edit = egui::TextEdit::singleline(&mut self.input)
                .frame(egui::Frame::NONE)
                .desired_width(f32::INFINITY)
                .font(FontId::new(16.0, FontFamily::Monospace))
                .text_color(Color32::WHITE)
                .hint_text(RichText::new("e.g. 1000000016000000063").italics().color(DIM));
            let response = ui.add_enabled(!running, edit);
            if !running && !response.has_focus() && !ui.ctx().memory(|m| m.focused().is_some()) {
                response.request_focus();
            }
            if !running {
                number_menu(&response, &mut self.input);
            }
        });
        // Like the terminal UI, keep only digits and the separators the parser ignores
        self.input.retain(|c| c.is_ascii_digit() || matches!(c, ' ' | ',' | '_'));
    }

    fn settings_ui(&mut self, ui: &mut egui::Ui) {
        let running = self.run.is_some();
        ui.columns(2, |cols| {
            cols[0].set_max_width(300.0);
            panel(&mut cols[0], "Method", BORDER, None, |ui| {
                for m in Method::ALL {
                    let selected = m == self.method;
                    let text = if selected {
                        RichText::new(format!("▶ {}", m.name())).color(Color32::BLACK).strong()
                    } else {
                        RichText::new(format!("  {}", m.name())).color(TEXT)
                    };
                    let row = egui::Button::new(text)
                        .fill(if selected { ACCENT } else { Color32::TRANSPARENT })
                        .stroke(Stroke::NONE)
                        .corner_radius(CornerRadius::same(4))
                        .min_size(egui::vec2(ui.available_width(), 24.0));
                    let response = ui.add_enabled(!running || selected, row).on_hover_text(m.description());
                    if response.clicked() {
                        self.method = m;
                    }
                }
            });
            panel(&mut cols[1], "Details", BORDER, None, |ui| {
                ui.label(RichText::new(self.method.name()).color(ACCENT).strong());
                ui.label(self.method.description());
                ui.add_space(10.0);
                ui.horizontal(|ui| {
                    ui.label("Threads:");
                    if ui.add_enabled(self.threads > 1, egui::Button::new("−").min_size(egui::vec2(26.0, 22.0))).clicked() {
                        self.threads -= 1;
                    }
                    ui.label(RichText::new(self.threads.to_string()).color(ACCENT).strong());
                    if ui.add_enabled(self.threads < self.max_threads, egui::Button::new("+").min_size(egui::vec2(26.0, 22.0))).clicked() {
                        self.threads += 1;
                    }
                    ui.label(RichText::new(format!("of {}   (+/- to change)", self.max_threads)).color(DIM));
                });
            });
        });
    }

    fn status_ui(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        panel(ui, "Status", BORDER, None, |ui| {
            let Some(run) = &self.run else {
                let valid = parse_number(&self.input).is_ok();
                ui.horizontal(|ui| {
                    if valid {
                        ui.label("Press");
                        ui.label(RichText::new("Enter").color(ACCENT).strong());
                        ui.label("to factor with");
                        ui.label(RichText::new(self.method.name()).strong());
                    } else {
                        ui.label(RichText::new("Enter a number of at least 2").color(DIM));
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let factor = egui::Button::new(RichText::new("  Factor  ").color(if valid { ACCENT } else { DIM }).strong())
                            .stroke(Stroke::new(1.0, if valid { ACCENT } else { BORDER }))
                            .fill(PANEL_BG);
                        if ui.add_enabled(valid, factor).clicked() {
                            self.start(&ctx);
                        }
                    });
                });
                return;
            };

            let cancelling = run.shared.cancel.load(Ordering::Relaxed);
            let progress = run.shared.progress.lock().unwrap().clone();
            let stage_elapsed = run.shared.stage_start.lock().unwrap().elapsed();
            let stage = progress.as_ref().map_or("Starting".to_string(), |p| p.stage.clone());
            let mut cancel_clicked = false;
            ui.horizontal(|ui| {
                // egui's drawn spinner: the terminal's braille spinner glyphs
                // aren't in egui's built-in fonts
                ui.add(egui::Spinner::new().color(ACCENT).size(14.0));
                ui.label(RichText::new(stage).strong());
                ui.label(RichText::new(format!("  {} digits with {}", run.n.to_string().len(), run.method.name())).color(DIM));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let cancel = egui::Button::new(RichText::new(if cancelling { " Cancelling… " } else { "  Cancel  " }).color(WARN))
                        .stroke(Stroke::new(1.0, WARN))
                        .fill(PANEL_BG);
                    cancel_clicked = ui.add_enabled(!cancelling, cancel).clicked();
                });
            });
            match progress.as_ref().and_then(|p| p.fraction()) {
                Some(f) => {
                    let label = match (f > 0.005).then(|| stage_elapsed.mul_f64((1.0 - f) / f)) {
                        Some(left) => format!("{:.0}%  ·  about {} left", f * 100.0, format_duration(left)),
                        None => format!("{:.0}%", f * 100.0),
                    };
                    let bar = egui::ProgressBar::new(f as f32)
                        .fill(ACCENT)
                        .corner_radius(CornerRadius::same(3))
                        .desired_height(20.0)
                        .text(RichText::new(label).color(Color32::WHITE).strong());
                    ui.scope(|ui| {
                        ui.visuals_mut().extreme_bg_color = GAUGE_BG;
                        ui.add(bar);
                    });
                }
                None => {
                    let done = progress.map_or(0, |p| p.done as u64);
                    ui.label(RichText::new(format!("{} iterations  ·  the time needed can't be known in advance", done)).color(DIM));
                }
            }
            ui.horizontal(|ui| {
                ui.label(format!("Elapsed {}", format_duration(run.start.elapsed())));
                if cancelling {
                    ui.label(RichText::new("cancelling…").color(WARN));
                } else {
                    ui.label(RichText::new("Esc to cancel").color(DIM));
                }
            });
            if cancel_clicked {
                run.shared.cancel.store(true, Ordering::Relaxed);
            }
        });
    }

    fn results_ui(&self, ui: &mut egui::Ui) {
        // Fill the rest of the window, like the terminal UI's results block
        let fill = (ui.available_height() - 28.0).max(40.0);
        panel(ui, "Results", BORDER, None, |ui| {
            ui.set_min_height(fill);
            if self.history.is_empty() {
                ui.label(RichText::new("No results yet").color(DIM));
                return;
            }
            egui::ScrollArea::vertical().auto_shrink([false, false]).max_height(fill).show(ui, |ui| {
                for o in self.history.iter().rev() {
                    ui.horizontal_wrapped(|ui| {
                        let r = ui.label(RichText::new(format!("{} =", o.n)).color(Color32::WHITE));
                        result_menu(&r, o);
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.add_space(14.0);
                        match &o.result {
                            Ok(factors) if factors.len() == 1 => {
                                let r = ui.label(RichText::new("prime").color(GOOD).strong());
                                result_menu(&r, o);
                            }
                            Ok(factors) => {
                                for (k, part) in product_parts(factors).iter().enumerate() {
                                    if k > 0 {
                                        ui.label(RichText::new("×").color(DIM));
                                    }
                                    let r = ui.label(RichText::new(part).color(GOOD).strong());
                                    result_menu(&r, o);
                                }
                            }
                            Err(Error::Cancelled) => {
                                ui.label(RichText::new("cancelled").color(WARN));
                            }
                            Err(e) => {
                                ui.label(RichText::new(e.to_string()).color(BAD));
                            }
                        }
                    });
                    ui.horizontal(|ui| {
                        ui.add_space(14.0);
                        ui.label(RichText::new(format!("{} · {}", o.method.name(), format_duration(o.elapsed))).color(DIM));
                        if let Ok(factors) = &o.result {
                            let copy = ui.add(egui::Button::new(RichText::new("copy").small().color(ACCENT)).frame(false)).on_hover_text("Copy the factors");
                            if copy.clicked() {
                                ui.ctx().copy_text(factors.iter().map(|f| f.to_string()).collect::<Vec<_>>().join(", "));
                            }
                        }
                    });
                    ui.add_space(6.0);
                }
            });
        });
    }

    fn footer_ui(&self, ui: &mut egui::Ui) {
        let mut job = LayoutJob::default();
        let font = FontId::new(13.0, FontFamily::Monospace);
        let key = TextFormat { font_id: font.clone(), color: ACCENT, ..Default::default() };
        let text = TextFormat { font_id: font.clone(), color: TEXT, ..Default::default() };
        let sep = TextFormat { font_id: font, color: DIM, ..Default::default() };
        let esc = if self.run.is_some() { " cancel" } else { " clear" };
        for (k, (keys, what)) in [("Enter", " factor"), ("↑↓", " method"), ("+/-", " threads"), ("Esc", esc)].iter().enumerate() {
            if k > 0 {
                job.append("  ·  ", 0.0, sep.clone());
            }
            job.append(keys, 0.0, key.clone());
            job.append(what, 0.0, text.clone());
        }
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            ui.label(job);
        });
    }
}

impl eframe::App for App {
    fn ui(&mut self, root: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = root.ctx().clone();
        self.poll();
        self.handle_keys(&ctx);
        if self.run.is_some() {
            // Keep the spinner, elapsed time and time left moving
            ctx.request_repaint_after(Duration::from_millis(100));
        }

        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(BG).inner_margin(Margin::same(14)))
            .show(root, |ui| {
                egui::Panel::bottom("footer").frame(egui::Frame::new().fill(BG).inner_margin(Margin::symmetric(0, 6))).show(ui, |ui| {
                    self.footer_ui(ui);
                });
                Self::banner_ui(ui);
                ui.add_space(12.0);
                self.input_ui(ui);
                ui.add_space(10.0);
                self.settings_ui(ui);
                ui.add_space(10.0);
                self.status_ui(ui);
                ui.add_space(10.0);
                self.results_ui(ui);
            });
    }

    fn on_exit(&mut self, _gl: Option<&eframe::glow::Context>) {
        // Stop a running factorization so the process can exit
        if let Some(run) = &self.run {
            run.shared.cancel.store(true, Ordering::Relaxed);
        }
    }
}
