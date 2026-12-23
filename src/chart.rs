//! A line chart as an SVG file.

use std::fmt::Write;

pub struct Line {
    pub name: String,
    pub points: Vec<(f64, f64)>,
}

pub struct Chart {
    pub x: String,
    pub y: String,
    pub lines: Vec<Line>,
    /// A place on the x axis worth pointing out, and what to call it.
    pub mark: Option<(f64, String)>,
}

const COLOURS: [&str; 4] = ["#257de0", "#f47230", "#00b894", "#f2a600"];
const WIDTH: f64 = 720.0;
const HEIGHT: f64 = 400.0;
const LEFT: f64 = 58.0;
const RIGHT: f64 = 700.0;
const TOP: f64 = 48.0;
const BOTTOM: f64 = 346.0;

impl Chart {
    /// Both axes are shares, from 0% to the largest x and to 100%.
    pub fn svg(&self) -> String {
        let most = self.lines.iter().flat_map(|l| &l.points).map(|p| p.0).fold(f64::MIN_POSITIVE, f64::max);
        let across = |x: f64| LEFT + (RIGHT - LEFT) * x / most;
        let up = |y: f64| BOTTOM - (BOTTOM - TOP) * y;
        let mut out = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {HEIGHT}" font-family="system-ui, sans-serif" font-size="13" fill="#5c6873"><rect width="{WIDTH}" height="{HEIGHT}" fill="#ffffff"/>"##
        );
        for i in 0..=5 {
            let share = f64::from(i) / 5.0;
            let (x, y) = (across(share * most), up(share));
            write!(out, r##"<path d="M{LEFT} {y:.1}H{RIGHT}" stroke="#e3e7ea"/><text x="{}" y="{:.1}" text-anchor="end">{:.0}%</text>"##, LEFT - 8.0, y + 4.5, share * 100.0)
                .unwrap();
            write!(out, r#"<text x="{x:.1}" y="{}" text-anchor="middle">{}%</text>"#, BOTTOM + 20.0, short(share * most * 100.0)).unwrap();
        }
        write!(out, r#"<text x="{}" y="{}" text-anchor="middle">{}</text>"#, f64::midpoint(LEFT, RIGHT), HEIGHT - 10.0, escape(&self.x)).unwrap();
        write!(out, r#"<text x="14" y="{0}" text-anchor="middle" transform="rotate(-90 14 {0})">{1}</text>"#, f64::midpoint(TOP, BOTTOM), escape(&self.y)).unwrap();
        if let Some((x, label)) = &self.mark {
            let x = across(*x);
            write!(out, r##"<path d="M{x:.1} {TOP}V{BOTTOM}" stroke="#5c6873" stroke-dasharray="4 4"/><text x="{:.1}" y="{}">{}</text>"##, x + 6.0, TOP + 12.0, escape(label))
                .unwrap();
        }
        let mut legend = LEFT;
        for (line, colour) in self.lines.iter().zip(COLOURS) {
            let path: Vec<String> = line.points.iter().map(|&(x, y)| format!("{:.1} {:.1}", across(x), up(y))).collect();
            write!(out, r#"<path d="M{}" fill="none" stroke="{colour}" stroke-width="2" stroke-linejoin="round"/>"#, path.join("L")).unwrap();
            for &(x, y) in &line.points {
                write!(out, r##"<circle cx="{:.1}" cy="{:.1}" r="4" fill="{colour}" stroke="#ffffff" stroke-width="1.5"/>"##, across(x), up(y)).unwrap();
            }
            write!(out, r##"<path d="M{legend} 20h18" stroke="{colour}" stroke-width="3"/><text x="{}" y="24.5" fill="#1d242b">{}</text>"##, legend + 24.0, escape(&line.name))
                .unwrap();
            legend += 24.0 + 7.4 * line.name.chars().count() as f64 + 26.0;
        }
        out + "</svg>\n"
    }
}

fn short(value: f64) -> String {
    let text = format!("{value:.1}");
    text.strip_suffix(".0").map_or(text.clone(), str::to_owned)
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;")
}

#[cfg(test)]
mod tests {
    use super::{Chart, Line};

    #[test]
    fn puts_points_where_they_belong() {
        let svg =
            Chart { x: "a < b".into(), y: "y".into(), lines: vec![Line { name: "one".into(), points: vec![(0.0, 0.0), (0.4, 1.0)] }], mark: Some((0.2, "half".into())) }.svg();
        assert!(svg.contains("M58.0 346.0L700.0 48.0"));
        assert!(svg.contains("M379.0 48V346"));
        assert!(svg.contains("a &lt; b") && svg.contains(">40%<") && svg.contains(">8%<"));
    }
}
