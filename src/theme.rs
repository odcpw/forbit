use f_suite_ui::mix;
use ftui::{PackedRgba as C, Style};
use std::path::{Path, PathBuf};
pub const NAMES: [&str; 3] = ["Omarchy", "Parchment", "Midnight"];

#[derive(Clone, Copy)]
pub struct Theme {
    pub bg: C,
    pub panel: C,
    pub fg: C,
    pub muted: C,
    pub accent: C,
    pub rule: C,
    pub selected: C,
}
impl Theme {
    pub fn load(mode: usize, path: &Path) -> Self {
        let (bg, fg, accent) = match mode {
            1 => (0xf4edda, 0x302e26, 0x80522e),
            2 => (0x101724, 0xdce4ee, 0x8fbcdc),
            _ => (0x111a17, 0xe4e9dc, 0xafd2a4),
        };
        let rgb = |n: u32| C::rgb((n >> 16) as u8, (n >> 8) as u8, n as u8);
        let (mut bg, mut fg, mut accent) = (rgb(bg), rgb(fg), rgb(accent));
        if mode == 0
            && let Ok(raw) = std::fs::read_to_string(path)
        {
            for line in raw.lines() {
                let Some((key, value)) = line.split_once('=') else {
                    continue;
                };
                let value = value
                    .trim()
                    .trim_start_matches(['\'', '"'])
                    .trim_start_matches('#');
                let Some(hex) = f_suite_ui::theme_color(value) else {
                    continue;
                };
                match key.trim() {
                    "accent" => accent = hex,
                    "background" => bg = hex,
                    "foreground" => fg = hex,
                    _ => {}
                }
            }
        }
        let mut result = Self {
            bg,
            fg,
            accent,
            panel: mix(bg, fg, 6),
            muted: mix(bg, fg, 68),
            rule: mix(bg, fg, 27),
            selected: mix(bg, accent, 24),
        };
        if std::env::var_os("NO_COLOR").is_some_and(|v| !v.is_empty()) {
            let c = C::TRANSPARENT;
            result = Self {
                bg: c,
                fg: c,
                accent: c,
                panel: c,
                muted: c,
                rule: c,
                selected: c,
            };
        }
        result
    }
    pub fn text(self) -> Style {
        Style::new().fg(self.fg)
    }
    pub fn dim(self) -> Style {
        Style::new().fg(self.muted)
    }
    pub fn key(self) -> Style {
        Style::new().fg(self.accent).bold()
    }
    pub fn selection(self) -> Style {
        if self.bg == C::TRANSPARENT {
            Style::new().reverse()
        } else {
            Style::new().bg(self.selected).fg(self.fg).bold()
        }
    }
}

pub fn colors_path() -> PathBuf {
    f_suite_ui::theme_path(dirs::state_dir(), dirs::home_dir())
}
