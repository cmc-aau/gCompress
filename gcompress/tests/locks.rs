//! Changes of one archive that overlap. In a file of its own, and as its only test: this process
//! holds a lock, which a command that another test starts at that moment would share until it runs.

use std::path::Path;
use std::process::{Command, Output};

fn gcompress(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gcompress")).args(args).output().expect("running gcompress")
}

fn ok(args: &[&str]) {
    let out = gcompress(args);
    assert!(out.status.success(), "gcompress {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
}

fn fails(args: &[&str], message: &str) {
    let out = gcompress(args);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains(message), "gcompress {args:?}: expected an error with {message:?}, got: {err}");
}

/// Third review, B51 and B54: an archive that is being changed is not replaced, and a change
/// planned on another state of the archive writes nothing.
#[test]
fn overlapping_changes_are_refused() {
    use gcompress::archive::{append_archive, AppendOptions, Archive, BuildOptions};
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let mut table = String::new();
    for i in 0..6 {
        let acc = format!("GCF_{i:09}.1");
        std::fs::write(p(&format!("{acc}.fna")), format!(">c{i}\n{}\n", ["ACGTTGCA", "GGATCCAT"][i % 2].repeat(500 + i))).unwrap();
        table += &format!("{acc}\t{}\td__B;p__P;c__C;o__O;f__F;g__G;s__G x\n", p(&format!("{acc}.fna")));
    }
    std::fs::write(p("g.tsv"), table).unwrap();
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    ok(&["build", "-g", &p("g.tsv"), "-o", &p("b.gcz"), "-q"]);
    let before = std::fs::read(&archive).unwrap();
    let held = std::fs::OpenOptions::new().write(true).open(&archive).unwrap();
    held.lock().unwrap();
    for args in [vec!["build", "-g", &p("g.tsv"), "-o", &archive, "--force", "-q"], vec!["subset", &p("b.gcz"), "--all", "-o", &archive, "--force", "-q"], vec!["compact", &p("b.gcz"), "-o", &archive, "--force", "-q"]] {
        fails(&args, "is being modified by another gcompress process");
        assert!(!d.join("a.gcz.tmp").exists());
    }
    assert!(std::fs::read(&archive).unwrap() == before);
    drop(held);
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "--force", "-q"]);

    let path = Path::new(&archive);
    let planned_on = Archive::open_to_change(path).unwrap().state;
    std::fs::write(p("t.tsv"), "accession\tx\nGCF_000000001.1\t1\n").unwrap();
    ok(&["table", "add", &archive, "t", &p("t.tsv"), "-q"]);
    let before = std::fs::read(&archive).unwrap();
    let change = |base| append_archive(path, &[], &[], &[], &BuildOptions::default(), &AppendOptions { drop_tables: vec!["t".into()], base, ..Default::default() });
    let e = change(Some(planned_on)).expect_err("the archive has changed").to_string();
    assert!(e.contains("was changed by another process"), "{e}");
    assert!(std::fs::read(&archive).unwrap() == before);
    change(Some(Archive::open_to_change(path).unwrap().state)).unwrap();
}
