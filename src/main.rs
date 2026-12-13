#![forbid(unsafe_code)]
mod theme;
mod view;

use anyhow::{Context, Result, ensure};
use f_suite_ui::{Menu, context_key, palette_key};
use fsqlite::{AsyncConnection, SqliteValue};
use ftui::{
    Cmd, Event, Frame, KeyCode as K, KeyEventKind, Model, Modifiers, MouseButton,
    MouseEventKind as Mouse, layout::Rect,
};
use serde_json::Value as V;
use std::{
    cell::RefCell,
    collections::HashMap,
    fs,
    io::IsTerminal,
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::Duration,
};
use theme::Theme;

fn root() -> Result<PathBuf> {
    Ok(match std::env::var_os("FORBIT_HOME") {
        Some(path) if !path.is_empty() => PathBuf::from(path),
        _ => dirs::data_local_dir()
            .context("No local data directory")?
            .join("forbit"),
    })
}
fn worker() -> Result<Command> {
    let project = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut c = Command::new(project.join(".venv/bin/python"));
    c.env("OPENBLAS_NUM_THREADS", "1")
        .env("OMP_NUM_THREADS", "1")
        .env("FORBIT_HOME", root()?)
        .arg("-u")
        .arg(project.join("engine/forbit.py"));
    Ok(c)
}
fn parse_field_args(arg: &str) -> Result<(String, String, String)> {
    let args: Vec<_> = arg.split_whitespace().collect();
    ensure!(args.len() == 3, "Expected UTC date, RA and Dec");
    let date = args[0];
    let parts: Vec<_> = date.split('-').collect();
    ensure!(
        parts.len() == 3
            && parts[0].len() == 4
            && parts[1].len() == 2
            && parts[2].len() == 2
            && parts.iter().all(|p| p.bytes().all(|b| b.is_ascii_digit()))
            && (1..=12).contains(&parts[1].parse::<u8>().unwrap_or(0))
            && (1..=31).contains(&parts[2].parse::<u8>().unwrap_or(0)),
        "Expected YYYY-MM-DD UTC date"
    );
    ensure!(
        !args[1].starts_with('-') && !args[2].starts_with("--"),
        "Invalid coordinates"
    );
    let ra: f64 = args[1].parse().context("Invalid RA")?;
    let dec: f64 = args[2].parse().context("Invalid Dec")?;
    ensure!(
        ra.is_finite() && (0.0..360.0).contains(&ra),
        "RA must be in [0, 360)"
    );
    ensure!(
        dec.is_finite() && (-75.0..=75.0).contains(&dec),
        "Dec must be in [-75, 75]"
    );
    Ok((date.to_owned(), format!("{ra}"), format!("{dec}")))
}

#[derive(Clone, Copy)]
enum Action {
    Key(K),
    Select(usize),
}
struct Job {
    child: Child,
    log: PathBuf,
}
struct Run {
    id: String,
    data: V,
}
fn label(v: &V) -> &str {
    v.as_str().unwrap_or("—")
}
fn array(v: &V) -> &[V] {
    v.as_array().map(Vec::as_slice).unwrap_or_default()
}
impl Run {
    fn result(&self) -> &V {
        &self.data["result"]
    }
    fn priority(&self) -> i32 {
        let r = self.result();
        match label(&r["status"]) {
            "Needs review" => 0,
            "Reported target" => 1,
            _ if r["kind"] == "Motion" => 2,
            "Catalog overlap" => 3,
            "Screened out" => 4,
            "Insufficient data" => 6,
            _ => 5,
        }
    }
}
struct Desk {
    db: AsyncConnection,
    runs: Vec<Run>,
    marks: HashMap<String, String>,
    filtered: Vec<usize>,
    idx: usize,
    track: usize,
    page: usize,
    scroll: usize,
    last_scroll: std::cell::Cell<usize>,
    query: String,
    field: Option<char>,
    input: String,
    note: String,
    help: bool,
    job: Option<Job>,
    menu: Menu<Action>,
    hits: RefCell<Vec<(Rect, Action)>>,
    theme: Theme,
    palette: usize,
    stamp: Option<std::time::SystemTime>,
}
fn theme_stamp() -> Option<std::time::SystemTime> {
    fs::metadata(theme::colors_path()).ok()?.modified().ok()
}
impl Desk {
    fn new() -> Result<Self> {
        let dir = root()?;
        fs::create_dir_all(dir.join("runs"))?;
        let db = AsyncConnection::open_sync(
            dir.join("review.db")
                .to_str()
                .context("Data path is not UTF-8")?
                .to_owned(),
        )?;
        db.execute_batch_sync(
            "PRAGMA busy_timeout=3000;
            CREATE TABLE IF NOT EXISTS review(id TEXT PRIMARY KEY, state TEXT NOT NULL);",
        )?;
        let mut marks = HashMap::new();
        for row in db.query_sync("SELECT id,state FROM review")? {
            let col = |i| {
                row.get(i)
                    .and_then(SqliteValue::as_text)
                    .map(str::to_owned)
                    .context("Invalid review record")
            };
            marks.insert(col(0)?, col(1)?);
        }
        let mut app = Self {
            db,
            runs: vec![],
            marks,
            filtered: vec![],
            idx: 0,
            track: 0,
            page: 0,
            scroll: 0,
            last_scroll: Default::default(),
            query: String::new(),
            input: String::new(),
            field: None,
            note: String::new(),
            help: false,
            job: None,
            menu: Menu::default(),
            hits: RefCell::default(),
            theme: Theme::load(0, &theme::colors_path()),
            palette: 0,
            stamp: theme_stamp(),
        };
        app.refresh()?;
        Ok(app)
    }
    fn current(&self) -> Option<&Run> {
        self.filtered.get(self.idx).map(|&i| &self.runs[i])
    }
    fn filter(&mut self) {
        let q = self.query.to_lowercase();
        self.filtered = self
            .runs
            .iter()
            .enumerate()
            .filter(|(_, r)| {
                if q.is_empty() {
                    return true;
                }
                let v = r.result();
                format!(
                    "{} {} {} {} {} {}",
                    r.id,
                    label(&v["title"]),
                    label(&v["status"]),
                    label(&v["kind"]),
                    self.marks.get(&r.id).map(String::as_str).unwrap_or(""),
                    array(&v["tracks"])
                        .iter()
                        .map(|t| label(&t["matches"][0]["name"]))
                        .collect::<Vec<_>>()
                        .join(" ")
                )
                .to_lowercase()
                .contains(&q)
            })
            .map(|(i, _)| i)
            .collect();
        self.select(0)
    }
    fn select(&mut self, i: usize) {
        self.idx = i.min(self.filtered.len().saturating_sub(1));
        self.track = 0;
        self.scroll = 0;
    }
    fn refresh(&mut self) -> Result<()> {
        let keep = self.current().map(|r| r.id.clone());
        let pos = (self.track, self.scroll);
        let mut runs = vec![];
        for entry in fs::read_dir(root()?.join("runs"))? {
            let p = entry?.path();
            if p.extension().is_none_or(|ext| ext != "json") {
                continue;
            }
            let id = p.file_stem().unwrap().to_string_lossy().into_owned();
            if id.len() != 64
                || !id
                    .bytes()
                    .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
            {
                continue;
            }
            let Ok(raw) = fs::read(&p) else {
                continue;
            };
            let Ok(data) = serde_json::from_slice::<V>(&raw) else {
                self.note = format!("Skipped unreadable record {}", &id[..12]);
                continue;
            };
            runs.push(Run { id, data });
        }
        runs.sort_by(|a, b| {
            a.priority()
                .cmp(&b.priority())
                .then_with(|| {
                    let n = |r: &Run| r.result()["score"].as_f64().unwrap_or_default();
                    n(b).total_cmp(&n(a))
                })
                .then_with(|| label(&b.data["created"]).cmp(label(&a.data["created"])))
        });
        self.runs = runs;
        self.filter();
        if let Some(id) = keep
            && let Some(i) = self.filtered.iter().position(|&j| self.runs[j].id == id)
        {
            self.idx = i;
            (self.track, self.scroll) = pos;
        }
        Ok(())
    }
    fn mark(&mut self) -> Result<()> {
        let id = self.current().context("Select a result first")?.id.clone();
        let state = match self.marks.get(&id).map(String::as_str) {
            Some("Follow up") => "Reviewed",
            Some("Reviewed") => "Unmarked",
            _ => "Follow up",
        };
        self.db.execute_with_params_sync(
            "INSERT OR REPLACE INTO review(id,state) VALUES (?,?)",
            &[id.clone().into(), state.into()],
        )?;
        self.marks.insert(id, state.into());
        self.note = format!("Saved locally · {state}");
        Ok(())
    }
    fn start(&mut self, args: &[&str]) -> Result<()> {
        ensure!(self.job.is_none(), "Another search is running · x stops it");
        let log = root()?.join(format!("job-{}.log", std::process::id()));
        let file = fs::File::create(&log)?;
        let child = worker()?
            .args(args)
            .stdin(Stdio::null())
            .stdout(file.try_clone()?)
            .stderr(file)
            .spawn()?;
        self.job = Some(Job { child, log });
        self.note = format!("Running {} …", args.join(" "));
        Ok(())
    }
    fn tick(&mut self) -> Result<()> {
        if self.palette == 0 && self.stamp != theme_stamp() {
            self.stamp = theme_stamp();
            self.theme = Theme::load(0, &theme::colors_path());
        }
        if let Some(job) = &mut self.job {
            let status = job.child.try_wait()?;
            let log = fs::read(&job.log)
                .map(|b| String::from_utf8_lossy(&b).into_owned())
                .unwrap_or_default();
            let line = log.lines().last().unwrap_or("Starting science worker");
            if let Some(status) = status {
                let log_path = job.log.clone();
                self.job = None;
                let _ = fs::remove_file(log_path);
                self.refresh()?;
                self.note = if status.success() {
                    if let Some(path) = line.strip_prefix("Saved ") {
                        format!(
                            "Saved in exports/{}",
                            Path::new(path)
                                .file_name()
                                .unwrap_or_default()
                                .to_string_lossy()
                        )
                    } else {
                        format!("Done · {line}")
                    }
                } else {
                    format!("Failed · {line}")
                };
            } else if self.note != line {
                self.note = line.to_string();
                if line.contains("fetching light curve") {
                    self.refresh()?
                }
            }
        }
        Ok(())
    }
    fn commands(&mut self, anchor: Option<(u16, u16)>) {
        let actions = [
            ('h', "Hunt the next usable ZTF night"),
            ('n', "Search next five M stars"),
            ('s', "Search by Kepler ID"),
            ('f', "Search a ZTF field"),
            ('b', "Run reference searches"),
            ('c', "Run injection and inversion"),
            ('v', "Verify selected run offline"),
            ('e', "Export verified ZIP"),
            ('m', "Mark for follow-up / reviewed / clear"),
            ('/', "Filter runs"),
            ('r', "Reload results"),
            ('x', "Stop active job"),
            ('?', "Keys and guide"),
            ('q', "Quit"),
        ];
        let items = actions
            .iter()
            .map(|&(c, s)| (Action::Key(K::Char(c)), s.to_owned(), c.to_string()))
            .collect();
        if anchor.is_some() {
            self.menu.open("Actions", items, anchor)
        } else {
            self.menu.palette("Actions", items)
        }
    }
    fn edit(&mut self, field: char, k: K) -> Result<()> {
        match k {
            K::Escape => {
                if field == '/' {
                    self.query.clear();
                    self.filter()
                }
                self.field = None;
            }
            K::Enter => {
                let arg = self.input.trim().to_owned();
                if field == 's' {
                    ensure!(
                        arg.parse::<u32>().is_ok_and(|n| n > 0 && n < 1_000_000_000),
                        "Enter a KIC number"
                    );
                    self.start(&["scan", &arg])?;
                }
                if field == 'f' {
                    let (date, ra, dec) = parse_field_args(&arg)?;
                    self.start(&["field", "--", &date, &ra, &dec])?;
                }
                self.field = None;
            }
            K::Backspace => {
                self.input.pop();
            }
            K::Char(c) if !c.is_control() && self.input.len() < 100 => self.input.push(c),
            _ => {}
        }
        if field == '/' && self.field.is_some() {
            self.query.clone_from(&self.input);
            self.filter()
        }
        Ok(())
    }
    fn act(&mut self, action: Action) -> Result<Cmd<Event>> {
        let k = match action {
            Action::Select(i) => {
                self.select(i);
                return Ok(Cmd::none());
            }
            Action::Key(k) => k,
        };
        if self.job.is_none() {
            self.note.clear()
        }
        if self.help {
            self.help = false;
            return Ok(Cmd::none());
        }
        match k {
            K::Char('q') => {
                ensure!(
                    self.job.is_none(),
                    "Search active · x stops it before quitting"
                );
                return Ok(Cmd::quit());
            }
            K::Escape => {
                if !self.query.is_empty() {
                    self.query.clear();
                    self.filter()
                } else {
                    self.page = 0;
                    self.scroll = 0
                }
            }
            K::Char('?') | K::F(1) => self.help = true,
            K::Down | K::Char('j') => self.select(self.idx + 1),
            K::Up | K::Char('k') => self.select(self.idx.saturating_sub(1)),
            K::Home => self.select(0),
            K::End => self.select(self.filtered.len()),
            K::Left | K::Char('[') => self.track = self.track.saturating_sub(1),
            K::Right | K::Char(']') => {
                if let Some(r) = self.current() {
                    self.track =
                        (self.track + 1).min(array(&r.result()["tracks"]).len().saturating_sub(1))
                }
            }
            K::Tab | K::Enter => {
                self.page = (self.page + 1) % 3;
                self.scroll = 0
            }
            K::Char(c @ '1'..='3') => {
                self.page = (c as u8 - b'1') as usize;
                self.scroll = 0
            }
            K::PageDown => self.scroll = (self.scroll + 6).min(self.last_scroll.get()),
            K::PageUp => self.scroll = self.scroll.min(self.last_scroll.get()).saturating_sub(6),
            K::Char('m') => self.mark()?,
            K::Char('r') => self.refresh()?,
            K::Char('b') => self.start(&["benchmark"])?,
            K::Char('n') => self.start(&["next", "5"])?,
            K::Char('h') => self.start(&["hunt"])?,
            K::Char('g') => self.scroll = 0,
            K::Char('G') => self.scroll = self.last_scroll.get(),
            K::Char('c') => self.start(&["controls"])?,
            K::Char(c @ ('/' | 's' | 'f')) => {
                self.field = Some(c);
                self.input = if c == '/' {
                    self.query.clone()
                } else {
                    String::new()
                };
            }
            K::Char(c @ ('v' | 'e')) => {
                let id = self.current().context("Select a result first")?.id.clone();
                self.start(&[if c == 'v' { "verify" } else { "export" }, &id])?;
            }
            K::Char('x') => {
                if let Some(mut job) = self.job.take() {
                    if job.child.try_wait()?.is_none() {
                        job.child.kill()?;
                        job.child.wait()?;
                    }
                    let _ = fs::remove_file(&job.log);
                    self.refresh()?;
                    self.note = "Stopped · completed reports kept".into();
                }
            }
            K::Char('+') => self.commands(None),
            _ => {}
        }
        Ok(Cmd::none())
    }
    fn event(&mut self, e: Event) -> Result<Cmd<Event>> {
        if let Event::Tick = e {
            self.tick()?;
            return Ok(Cmd::none());
        }
        if self.menu.is_open() {
            if let Some(a) = self.menu.input(&e) {
                return self.act(a);
            }
            return Ok(Cmd::none());
        }
        match e {
            Event::Key(k) if k.kind != KeyEventKind::Release => {
                if let Some(c) = self.field {
                    self.note.clear();
                    self.edit(c, k.code)?
                } else if palette_key(&k) || context_key(&k) {
                    self.commands(None)
                } else if k.modifiers.contains(Modifiers::CTRL) && k.code == K::Char('t') {
                    self.palette = (self.palette + 1) % 3;
                    self.theme = Theme::load(self.palette, &theme::colors_path());
                    self.note = theme::NAMES[self.palette].into();
                } else if k.modifiers.contains(Modifiers::CTRL) && k.code == K::Char('c') {
                    return self.act(Action::Key(K::Char('q')));
                } else if !k.modifiers.contains(Modifiers::CTRL)
                    && !k.modifiers.contains(Modifiers::ALT)
                {
                    return self.act(Action::Key(k.code));
                }
            }
            Event::Mouse(m) if self.field.is_none() => {
                let hit = self
                    .hits
                    .borrow()
                    .iter()
                    .find(|(r, _)| r.contains(m.x, m.y))
                    .map(|(_, a)| *a);
                match m.kind {
                    Mouse::ScrollDown => return self.act(Action::Key(K::Down)),
                    Mouse::ScrollUp => return self.act(Action::Key(K::Up)),
                    Mouse::Down(MouseButton::Right) => {
                        if let Some(Action::Select(i)) = hit {
                            self.select(i)
                        }
                        self.commands(Some((m.x, m.y)))
                    }
                    Mouse::Down(MouseButton::Left) => {
                        if let Some(action) = hit {
                            return self.act(action);
                        }
                    }
                    _ => {}
                }
            }
            _ => {}
        }
        Ok(Cmd::none())
    }
}
impl Drop for Desk {
    fn drop(&mut self) {
        if let Some(mut job) = self.job.take() {
            if job.child.try_wait().ok().flatten().is_none() {
                let _ = job.child.kill();
                let _ = job.child.wait();
            }
            let _ = fs::remove_file(&job.log);
        }
    }
}
impl Model for Desk {
    type Message = Event;
    fn init(&mut self) -> Cmd<Event> {
        Cmd::tick(Duration::from_millis(600))
    }
    fn update(&mut self, e: Event) -> Cmd<Event> {
        self.event(e).unwrap_or_else(|e| {
            self.note = format!("{e:#}");
            Cmd::none()
        })
    }
    fn view(&self, f: &mut Frame) {
        view::draw(self, f);
        let t = self.theme;
        self.menu
            .draw(f, t.text().bg(t.panel), t.selection(), t.key().bg(t.panel));
    }
}
fn main() -> Result<()> {
    if std::env::args_os().len() > 1 {
        use std::os::unix::process::CommandExt;
        return Err(worker()?.args(std::env::args_os().skip(1)).exec().into());
    }
    ensure!(
        std::io::stdout().is_terminal(),
        "Open forbit in a terminal or use forbit --help"
    );
    ftui::App::fullscreen(Desk::new()?).with_mouse().run()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_args_validation() {
        assert_eq!(
            parse_field_args("2021-03-05 170.39 5.08").unwrap(),
            ("2021-03-05".into(), "170.39".into(), "5.08".into())
        );
        assert!(parse_field_args("2021-03-05 170.39 -12.5").is_ok());
        assert!(parse_field_args("--refresh 170.39 5.08").is_err());
        assert!(parse_field_args("2021-03-05 --size 5.08").is_err());
        assert!(parse_field_args("2021-13-05 170.39 5.08").is_err());
        assert!(parse_field_args("2021-03-05 360.0 5.08").is_err());
        assert!(parse_field_args("2021-03-05 170.39 80.0").is_err());
        assert!(parse_field_args("2021-03-05 170.39").is_err());
    }
}
