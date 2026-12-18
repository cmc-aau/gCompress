//! UTC timestamps for the catalogue, without a date library.
//!
//! Archives store `2026-12-18T09:30:00Z`. Builds before `info` existed stored the debug form of
//! `SystemTime` (`SystemTime { tv_sec: 1797586200, tv_nsec: 0 }`); [`parse`] and [`humanize`]
//! read both.

use std::time::{SystemTime, UNIX_EPOCH};

pub fn now_secs() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs())
}

pub fn now_iso() -> String {
    utc_iso(now_secs())
}

/// Seconds since the Unix epoch as `YYYY-MM-DDThh:mm:ssZ`.
pub fn utc_iso(secs: u64) -> String {
    let (days, rem) = ((secs / 86_400) as i64, secs % 86_400);
    // days since 1970-01-01 to a civil date (proleptic Gregorian)
    let z = days + 719_468;
    let (era, doe) = (z.div_euclid(146_097), z.rem_euclid(146_097));
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z", rem / 3_600, rem % 3_600 / 60, rem % 60)
}

/// Seconds since the Unix epoch from a stored timestamp, in either form.
pub fn parse(s: &str) -> Option<u64> {
    let s = s.trim();
    if let Some(rest) = s.strip_prefix("SystemTime { tv_sec: ") {
        let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
        return digits.parse().ok();
    }
    let b = s.as_bytes();
    if b.len() != 20 || b[4] != b'-' || b[7] != b'-' || b[10] != b'T' || b[13] != b':' || b[16] != b':' || b[19] != b'Z' {
        return None;
    }
    let num = |r: std::ops::Range<usize>| s.get(r)?.parse::<i64>().ok();
    let (y, m, d) = (num(0..4)?, num(5..7)?, num(8..10)?);
    let (hh, mm, ss) = (num(11..13)?, num(14..16)?, num(17..19)?);
    if !(1..=12).contains(&m) || !(1..=31).contains(&d) || hh > 23 || mm > 59 || ss > 60 {
        return None;
    }
    let y = y - i64::from(m <= 2);
    let (era, yoe) = (y.div_euclid(400), y.rem_euclid(400));
    let doy = (153 * (m + if m > 2 { -3 } else { 9 }) + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    let days = era * 146_097 + doe - 719_468;
    u64::try_from(days * 86_400 + hh * 3_600 + mm * 60 + ss).ok()
}

/// `text` with every old-style `SystemTime { .. }` timestamp rewritten as ISO 8601.
pub fn humanize(text: &str) -> String {
    const OPEN: &str = "SystemTime { tv_sec: ";
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(i) = rest.find(OPEN) {
        let tail = &rest[i..];
        match (parse(tail), tail.find('}')) {
            (Some(secs), Some(close)) => {
                out.push_str(&rest[..i]);
                out.push_str(&utc_iso(secs));
                rest = &tail[close + 1..];
            }
            _ => {
                out.push_str(&rest[..i + OPEN.len()]);
                rest = &tail[OPEN.len()..];
            }
        }
    }
    out.push_str(rest);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iso_roundtrip() {
        assert_eq!(utc_iso(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_iso(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(utc_iso(1_709_251_199), "2024-02-29T23:59:59Z");
        assert_eq!(utc_iso(4_102_444_800), "2100-01-01T00:00:00Z");
        for secs in [0, 59, 86_399, 86_400, 951_782_400, 1_709_251_199, 1_797_586_200, 4_102_444_800, 32_503_679_999] {
            assert_eq!(parse(&utc_iso(secs)), Some(secs), "{secs}");
        }
        assert_eq!(parse("yesterday"), None);
        assert_eq!(parse("2026-13-01T00:00:00Z"), None);
    }

    #[test]
    fn reads_old_debug_form() {
        let old = "SystemTime { tv_sec: 951782400, tv_nsec: 123456789 }";
        assert_eq!(parse(old), Some(951_782_400));
        assert_eq!(humanize(&format!("a=1 | append {old}: b=2")), "a=1 | append 2000-02-29T00:00:00Z: b=2");
        assert_eq!(humanize("no timestamps"), "no timestamps");
        assert_eq!(humanize("SystemTime { tv_sec: oops"), "SystemTime { tv_sec: oops");
    }
}
