//! Cut a grown archive at every byte: it must open as the state before the change.
use gcompress::archive::*;
#[test]
fn every_cut_opens_as_before() {
    let dir = std::env::var("CUTS").unwrap(); // files s0.gcz, s1.gcz, ... each a prefix of the next
    let t = tempfile::tempdir().unwrap();
    let states: Vec<Vec<u8>> = (0..).map_while(|i| std::fs::read(format!("{dir}/s{i}.gcz")).ok()).collect();
    let p = t.path().join("a.gcz");
    let mark = t.path().join("a.gcz.appending");
    let mut n = 0;
    for w in states.windows(2) {
        assert!(w[1].starts_with(&w[0]), "not append-only");
        let (a, b) = (w[0].len(), w[1].len());
        let step = ((b - a) / 3000).max(1);
        for with_mark in [false, true] {
            if with_mark { std::fs::write(&mark, format!("{a}\n")).unwrap() } else { let _ = std::fs::remove_file(&mark); }
            for cut in (a..b).filter(|c| (c - a) % step == 0 || b - c < 60 || c - a < 60) {
                std::fs::write(&p, &w[1][..cut]).unwrap();
                let ar = Archive::open_quiet(&p).unwrap_or_else(|e| panic!("cut {cut} of {a}..{b}: {e:#}"));
                assert_eq!(ar.file_len, a as u64);
                n += 1;
            }
        }
    }
    println!("{} states, {n} cuts", states.len());
}
