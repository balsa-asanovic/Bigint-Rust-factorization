//! Interactive terminal UI, shown when `factorize` is started without a number.

use crate::{format_product, parse_number};
use factorization::{factorize, Error, Method, Observer, Options, Progress};
use num_bigint::BigUint;
use ratatui::crossterm::event::{self, Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span, Text};
use ratatui::widgets::{Block, BorderType, Gauge, List, ListItem, ListState, Padding, Paragraph, Wrap};
use ratatui::{DefaultTerminal, Frame};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

const ACCENT: Color = Color::Cyan;
const DIM: Color = Color::DarkGray;
const GOOD: Color = Color::Green;
const WARN: Color = Color::Yellow;
const BAD: Color = Color::Red;

/// "factorize" in box-drawing letters, three rows high
const BANNER: [&str; 3] = [
    "┏━╸┏━┓┏━╸╺┳╸┏━┓┏━┓╻╺━┓┏━╸",
    "┣╸ ┣━┫┃   ┃ ┃ ┃┣┳┛┃┏━┛┣╸ ",
    "╹  ╹ ╹┗━╸ ╹ ┗━┛╹┗╸╹┗━╸┗━╸",
];
/// Column where each banner letter starts, for the colour gradient
const LETTER_STARTS: [usize; 9] = [0, 3, 6, 9, 12, 15, 18, 19, 22];
const GRADIENT: [Color; 9] = [
    Color::Rgb(0, 200, 255),
    Color::Rgb(0, 175, 255),
    Color::Rgb(40, 150, 255),
    Color::Rgb(80, 130, 255),
    Color::Rgb(120, 110, 255),
    Color::Rgb(150, 95, 250),
    Color::Rgb(180, 85, 240),
    Color::Rgb(200, 80, 230),
    Color::Rgb(220, 75, 215),
];

const SPINNER: [&str; 10] = ["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"];

/// Progress and log lines a running factorization shares with the UI
struct Shared {
    progress: Mutex<Option<Progress>>,
    stage_start: Mutex<Instant>,
    logs: Mutex<Vec<String>>,
    cancel: AtomicBool,
}

impl Observer for Shared {
    fn progress(&self, p: &Progress) {
        let mut current = self.progress.lock().unwrap();
        if current.as_ref().map_or(true, |c| c.stage != p.stage) {
            *self.stage_start.lock().unwrap() = Instant::now();
        }
        *current = Some(p.clone());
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

struct Outcome {
    n: BigUint,
    method: Method,
    result: Result<Vec<BigUint>, Error>,
    elapsed: Duration,
}

struct App {
    input: String,
    /// Cursor position in `input` (input is ASCII, so bytes = characters)
    cursor: usize,
    methods: ListState,
    threads: usize,
    max_threads: usize,
    options: Options,
    run: Option<Run>,
    history: Vec<Outcome>,
    frame: usize,
    quit: bool,
}

/// Runs the interactive UI until the user quits; afterwards the results of
/// this session are printed to the normal terminal so they can be copied
pub fn run(options: Options) -> std::io::Result<()> {
    let max_threads = std::thread::available_parallelism().map_or(1, |t| t.get());
    let mut app = App {
        input: String::new(),
        cursor: 0,
        methods: ListState::default().with_selected(Some(0)),
        threads: options.threads.clamp(1, max_threads.max(options.threads)),
        max_threads: max_threads.max(options.threads),
        options,
        run: None,
        history: Vec::new(),
        frame: 0,
        quit: false,
    };
    let mut terminal = ratatui::init();
    let result = app.event_loop(&mut terminal);
    ratatui::restore();

    for outcome in app.history.iter().rev() {
        print_outcome(outcome);
    }
    result
}

fn print_outcome(o: &Outcome) {
    match &o.result {
        Ok(factors) => println!("{} = {}   ({}, {})", o.n, format_product(factors, &o.n), o.method.name(), format_duration(o.elapsed)),
        Err(e) => println!("{}: {} ({})", o.n, e, o.method.name()),
    }
}

impl App {
    fn method(&self) -> Method {
        Method::ALL[self.methods.selected().unwrap_or(0)]
    }

    fn event_loop(&mut self, terminal: &mut DefaultTerminal) -> std::io::Result<()> {
        while !self.quit {
            self.poll_run();
            self.frame = self.frame.wrapping_add(1);
            terminal.draw(|f| self.draw(f))?;
            if event::poll(Duration::from_millis(100))? {
                match event::read()? {
                    Event::Key(key) if key.kind != KeyEventKind::Release => self.on_key(key),
                    Event::Paste(text) => self.insert(&text),
                    _ => {}
                }
            }
        }
        // Stop a run still going before leaving
        if let Some(run) = &mut self.run {
            run.shared.cancel.store(true, Ordering::Relaxed);
            if let Some(h) = run.handle.take() {
                let _ = h.join();
            }
        }
        Ok(())
    }

    fn on_key(&mut self, key: KeyEvent) {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        match key.code {
            KeyCode::Char('c') | KeyCode::Char('q') if ctrl => self.quit = true,
            KeyCode::Esc => match &self.run {
                Some(run) => run.shared.cancel.store(true, Ordering::Relaxed),
                None if !self.input.is_empty() => {
                    self.input.clear();
                    self.cursor = 0;
                }
                None => self.quit = true,
            },
            KeyCode::Enter => self.start(),
            KeyCode::Up => self.move_method(-1),
            KeyCode::Down | KeyCode::Tab => self.move_method(1),
            KeyCode::BackTab => self.move_method(-1),
            KeyCode::Char('+') | KeyCode::PageUp => self.threads = (self.threads + 1).min(self.max_threads),
            KeyCode::Char('-') | KeyCode::PageDown => self.threads = self.threads.saturating_sub(1).max(1),
            KeyCode::Left => self.cursor = self.cursor.saturating_sub(1),
            KeyCode::Right => self.cursor = (self.cursor + 1).min(self.input.len()),
            KeyCode::Home => self.cursor = 0,
            KeyCode::End => self.cursor = self.input.len(),
            KeyCode::Backspace if self.cursor > 0 && self.run.is_none() => {
                self.cursor -= 1;
                self.input.remove(self.cursor);
            }
            KeyCode::Delete if self.cursor < self.input.len() && self.run.is_none() => {
                self.input.remove(self.cursor);
            }
            KeyCode::Char(c) if !ctrl => self.insert(&c.to_string()),
            _ => {}
        }
    }

    /// Typed or pasted text: keeps digits and the separators the parser ignores
    fn insert(&mut self, text: &str) {
        if self.run.is_some() {
            return;
        }
        for c in text.chars().filter(|c| c.is_ascii_digit() || matches!(c, ' ' | ',' | '_')) {
            self.input.insert(self.cursor, c);
            self.cursor += 1;
        }
    }

    fn move_method(&mut self, step: isize) {
        if self.run.is_some() {
            return;
        }
        let len = Method::ALL.len() as isize;
        let i = self.methods.selected().unwrap_or(0) as isize;
        self.methods.select(Some((i + step).rem_euclid(len) as usize));
    }

    fn start(&mut self) {
        if self.run.is_some() {
            return;
        }
        let Ok(n) = parse_number(&self.input) else { return };
        let shared = Arc::new(Shared {
            progress: Mutex::new(None),
            stage_start: Mutex::new(Instant::now()),
            logs: Mutex::new(Vec::new()),
            cancel: AtomicBool::new(false),
        });
        let mut options = self.options.clone();
        options.threads = self.threads;
        let (worker, worker_n, method) = (shared.clone(), n.clone(), self.method());
        let handle = std::thread::spawn(move || factorize(&worker_n, method, &options, worker.as_ref()));
        self.run = Some(Run { shared, n, method, start: Instant::now(), handle: Some(handle) });
    }

    fn poll_run(&mut self) {
        let done = self.run.as_ref().is_some_and(|r| r.handle.as_ref().is_some_and(|h| h.is_finished()));
        if done {
            let mut run = self.run.take().unwrap();
            let result = run.handle.take().unwrap().join().unwrap_or_else(|_| Err(Error::Failed("the worker thread crashed".into())));
            self.history.push(Outcome { n: run.n, method: run.method, result, elapsed: run.start.elapsed() });
        }
    }

    fn draw(&mut self, f: &mut Frame) {
        let [banner, input, settings, status, history, footer] = Layout::vertical([
            Constraint::Length(5),
            Constraint::Length(3),
            Constraint::Length(Method::ALL.len() as u16 + 2),
            Constraint::Length(5),
            Constraint::Min(3),
            Constraint::Length(1),
        ])
        .areas(f.area());
        self.draw_banner(f, banner);
        self.draw_input(f, input);
        self.draw_settings(f, settings);
        self.draw_status(f, status);
        self.draw_history(f, history);
        self.draw_footer(f, footer);
    }

    fn draw_banner(&self, f: &mut Frame, area: Rect) {
        let mut lines: Vec<Line> = BANNER
            .iter()
            .map(|row| {
                let chars: Vec<char> = row.chars().collect();
                let spans = (0..LETTER_STARTS.len())
                    .map(|k| {
                        let end = LETTER_STARTS.get(k + 1).copied().unwrap_or(chars.len());
                        let s: String = chars[LETTER_STARTS[k]..end].iter().collect();
                        Span::styled(s, Style::new().fg(GRADIENT[k]).add_modifier(Modifier::BOLD))
                    })
                    .collect::<Vec<_>>();
                Line::from(spans)
            })
            .collect();
        lines.push(Line::from(vec![
            Span::styled("Integer factorization", Style::new().bold()),
            Span::styled(format!("  ·  trial division, Fermat, Pollard's rho, quadratic sieve  ·  v{}", env!("CARGO_PKG_VERSION")), Style::new().fg(DIM)),
        ]));
        f.render_widget(Paragraph::new(lines).block(Block::new().padding(Padding::new(2, 0, 1, 0))), area);
    }

    fn draw_input(&self, f: &mut Frame, area: Rect) {
        let parsed = parse_number(&self.input);
        let (color, note) = match &parsed {
            _ if self.input.is_empty() => (ACCENT, Span::styled(" type or paste a number ", Style::new().fg(DIM))),
            Ok(n) => (ACCENT, Span::styled(format!(" {} digits ", n.to_string().len()), Style::new().fg(DIM))),
            Err(e) => (BAD, Span::styled(format!(" {} ", e), Style::new().fg(BAD))),
        };
        let block = Block::bordered()
            .border_type(BorderType::Rounded)
            .border_style(Style::new().fg(if self.run.is_some() { DIM } else { color }))
            .title(Span::styled(" Number ", Style::new().bold()))
            .title_bottom(Line::from(note).right_aligned())
            .padding(Padding::horizontal(1));
        let inner = block.inner(area);
        // Keep the cursor visible in long numbers by scrolling horizontally
        let width = inner.width.max(1) as usize;
        let scroll = self.cursor.saturating_sub(width.saturating_sub(1));
        let visible: String = self.input.chars().skip(scroll).take(width).collect();
        let text = if self.input.is_empty() {
            Line::styled("e.g. 1000000016000000063", Style::new().fg(DIM).italic())
        } else {
            Line::styled(visible, Style::new().fg(Color::White).bold())
        };
        f.render_widget(Paragraph::new(text).block(block), area);
        if self.run.is_none() {
            f.set_cursor_position((inner.x + (self.cursor - scroll) as u16, inner.y));
        }
    }

    fn draw_settings(&mut self, f: &mut Frame, area: Rect) {
        let [left, right] = Layout::horizontal([Constraint::Length(30), Constraint::Min(20)]).areas(area);
        let items: Vec<ListItem> = Method::ALL.iter().map(|m| ListItem::new(format!(" {} ", m.name()))).collect();
        let list = List::new(items)
            .block(Block::bordered().border_type(BorderType::Rounded).border_style(Style::new().fg(DIM)).title(Span::styled(" Method ", Style::new().bold())))
            .highlight_style(Style::new().fg(Color::Black).bg(ACCENT).bold())
            .highlight_symbol("▶");
        f.render_stateful_widget(list, left, &mut self.methods);

        let method = self.method();
        let details = vec![
            Line::styled(method.name(), Style::new().fg(ACCENT).bold()),
            Line::raw(method.description()),
            Line::raw(""),
            Line::from(vec![
                Span::raw("Threads: "),
                Span::styled(format!("{}", self.threads), Style::new().fg(ACCENT).bold()),
                Span::styled(format!(" of {}   (+/- to change)", self.max_threads), Style::new().fg(DIM)),
            ]),
        ];
        f.render_widget(
            Paragraph::new(details).wrap(Wrap { trim: true }).block(
                Block::bordered().border_type(BorderType::Rounded).border_style(Style::new().fg(DIM)).padding(Padding::horizontal(1)),
            ),
            right,
        );
    }

    fn draw_status(&self, f: &mut Frame, area: Rect) {
        let block = Block::bordered().border_type(BorderType::Rounded).border_style(Style::new().fg(DIM)).title(Span::styled(" Status ", Style::new().bold())).padding(Padding::horizontal(1));
        let inner = block.inner(area);
        f.render_widget(block, area);
        let [line1, line2, line3] = Layout::vertical([Constraint::Length(1); 3]).areas(inner);

        let Some(run) = &self.run else {
            let hint = if parse_number(&self.input).is_ok() {
                Line::from(vec![Span::raw("Press "), Span::styled("Enter", Style::new().fg(ACCENT).bold()), Span::raw(" to factor with "), Span::styled(self.method().name(), Style::new().bold())])
            } else {
                Line::styled("Enter a number of at least 2", Style::new().fg(DIM))
            };
            f.render_widget(Paragraph::new(hint), line1);
            return;
        };

        let spinner = SPINNER[self.frame % SPINNER.len()];
        let elapsed = run.start.elapsed();
        let cancelling = run.shared.cancel.load(Ordering::Relaxed);
        let progress = run.shared.progress.lock().unwrap().clone();
        let stage_elapsed = run.shared.stage_start.lock().unwrap().elapsed();
        let stage = progress.as_ref().map_or("Starting".to_string(), |p| p.stage.clone());
        f.render_widget(
            Paragraph::new(Line::from(vec![
                Span::styled(format!("{} ", spinner), Style::new().fg(ACCENT)),
                Span::styled(stage, Style::new().bold()),
                Span::styled(format!("   {} digits with {}", run.n.to_string().len(), run.method.name()), Style::new().fg(DIM)),
            ])),
            line1,
        );
        match progress.as_ref().and_then(|p| p.fraction()) {
            Some(fr) => {
                let label = match (fr > 0.005).then(|| stage_elapsed.mul_f64((1.0 - fr) / fr)) {
                    Some(left) => format!("{:.0}%  ·  about {} left", fr * 100.0, format_duration(left)),
                    None => format!("{:.0}%", fr * 100.0),
                };
                f.render_widget(Gauge::default().ratio(fr).label(label).gauge_style(Style::new().fg(ACCENT).bg(Color::Rgb(30, 30, 40))), line2);
            }
            None => {
                let done = progress.map_or(0, |p| p.done as u64);
                f.render_widget(
                    Paragraph::new(Line::styled(format!("{} iterations  ·  the time needed can't be known in advance", done), Style::new().fg(DIM))),
                    line2,
                );
            }
        }
        let tail = if cancelling { Span::styled("  cancelling…", Style::new().fg(WARN)) } else { Span::styled("  Esc to cancel", Style::new().fg(DIM)) };
        f.render_widget(Paragraph::new(Line::from(vec![Span::raw(format!("Elapsed {}", format_duration(elapsed))), tail])), line3);
    }

    fn draw_history(&self, f: &mut Frame, area: Rect) {
        let block = Block::bordered().border_type(BorderType::Rounded).border_style(Style::new().fg(DIM)).title(Span::styled(" Results ", Style::new().bold())).padding(Padding::horizontal(1));
        if self.history.is_empty() {
            f.render_widget(Paragraph::new(Line::styled("No results yet", Style::new().fg(DIM))).block(block), area);
            return;
        }
        let mut text = Text::default();
        for o in self.history.iter().rev() {
            text.lines.push(Line::from(vec![Span::styled(o.n.to_string(), Style::new().fg(Color::White)), Span::raw(" =")]));
            match &o.result {
                Ok(factors) => {
                    let mut spans = vec![Span::raw("  ")];
                    if factors.len() == 1 {
                        spans.push(Span::styled("prime", Style::new().fg(GOOD).bold()));
                    } else {
                        for (k, part) in format_product(factors, &o.n).split(" * ").enumerate() {
                            if k > 0 {
                                spans.push(Span::styled(" × ", Style::new().fg(DIM)));
                            }
                            spans.push(Span::styled(part.to_string(), Style::new().fg(GOOD).bold()));
                        }
                    }
                    text.lines.push(Line::from(spans));
                }
                Err(Error::Cancelled) => text.lines.push(Line::styled("  cancelled", Style::new().fg(WARN))),
                Err(e) => text.lines.push(Line::styled(format!("  {}", e), Style::new().fg(BAD))),
            }
            text.lines.push(Line::styled(format!("  {} · {}", o.method.name(), format_duration(o.elapsed)), Style::new().fg(DIM)));
            text.lines.push(Line::raw(""));
        }
        f.render_widget(Paragraph::new(text).wrap(Wrap { trim: false }).block(block), area);
    }

    fn draw_footer(&self, f: &mut Frame, area: Rect) {
        let key = |k: &'static str| Span::styled(k, Style::new().fg(ACCENT).bold());
        let sep = || Span::styled("  ·  ", Style::new().fg(DIM));
        let line = Line::from(vec![
            Span::raw(" "),
            key("Enter"), Span::raw(" factor"), sep(),
            key("↑↓"), Span::raw(" method"), sep(),
            key("+/-"), Span::raw(" threads"), sep(),
            key("Esc"), Span::raw(if self.run.is_some() { " cancel" } else if self.input.is_empty() { " quit" } else { " clear" }), sep(),
            key("Ctrl+C"), Span::raw(" quit"),
        ]);
        f.render_widget(Paragraph::new(line), area);
    }
}

pub fn format_duration(d: Duration) -> String {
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

#[cfg(test)]
mod tests {
    use super::*;
    use ratatui::backend::TestBackend;
    use ratatui::Terminal;

    fn app() -> App {
        App {
            input: String::new(),
            cursor: 0,
            methods: ListState::default().with_selected(Some(0)),
            threads: 4,
            max_threads: 4,
            options: Options::default(),
            run: None,
            history: Vec::new(),
            frame: 0,
            quit: false,
        }
    }

    fn render(app: &mut App, w: u16, h: u16) -> String {
        let mut terminal = Terminal::new(TestBackend::new(w, h)).unwrap();
        terminal.draw(|f| app.draw(f)).unwrap();
        let buf = terminal.backend().buffer().clone();
        (0..h)
            .map(|y| (0..w).map(|x| buf[(x, y)].symbol().to_string()).collect::<String>().trim_end().to_string())
            .collect::<Vec<_>>()
            .join("\n")
    }

    #[test]
    fn screens_render() {
        let mut a = app();
        let empty = render(&mut a, 100, 36);
        assert!(empty.contains("type or paste a number"));
        assert!(empty.contains("No results yet"));

        a.insert("1000000016000000063");
        a.move_method(1);
        assert!(render(&mut a, 100, 36).contains("Press Enter to factor with Trial division"));
        a.move_method(-1);
        let typed = render(&mut a, 100, 36);
        assert!(typed.contains("19 digits"));
        assert!(typed.contains("Press Enter to factor with Auto"));

        a.start();
        while a.run.is_some() {
            std::thread::sleep(Duration::from_millis(20));
            a.poll_run();
        }
        let done = render(&mut a, 100, 36);
        assert!(done.contains("1000000007 × 1000000009"), "{}", done);
        if std::env::var("SHOW_TUI").is_ok() {
            println!("{}\n\n{}", typed, done);
        }

        // Small terminals must not panic
        render(&mut a, 40, 12);
        render(&mut a, 10, 3);
    }
}
