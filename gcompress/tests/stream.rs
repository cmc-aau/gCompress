//! Second review, B28: parallel work started while a genome stream is being consumed must not
//! wait for the stream's threads, which wait for the consumer. Its own process, so that the
//! global thread pool can be made small.

use std::process::Command;
use std::sync::Arc;
use std::time::Duration;

#[test]
fn nested_work_inside_a_stream_does_not_hang() {
    rayon::ThreadPoolBuilder::new().num_threads(2).build_global().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut table = String::new();
    let mut seed = 0x2545f4914f6cdd1du64;
    for i in 0..40 {
        let seq: String = (0..5_000)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                ['A', 'C', 'G', 'T'][(seed % 4) as usize]
            })
            .collect();
        let path = d.join(format!("g{i}.fna"));
        std::fs::write(&path, format!(">c{i}\n{seq}\n")).unwrap();
        table += &format!("GCF_{i:09}.1\t{}\td__Bacteria;p__P;c__C;o__O;f__F;g__G{};s__G{} sp{i}\n", path.display(), i % 7, i % 7);
    }
    std::fs::write(d.join("g.tsv"), table).unwrap();
    let archive = d.join("a.gcz");
    let out = Command::new(env!("CARGO_BIN_EXE_gcompress")).args(["build", "-g", d.join("g.tsv").to_str().unwrap(), "-o", archive.to_str().unwrap(), "--min-pack-bases", "10000", "-q"]).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));

    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let ar = Arc::new(gcompress::archive::Archive::open(&archive).unwrap());
        let all: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
        let (mut outer, mut inner) = (0, 0);
        for g in ar.stream(all.clone(), true) {
            g.unwrap();
            outer += 1;
            if outer == 1 {
                // a second stream, and work on the global pool, while the first one waits
                for g in ar.stream(all.clone(), false) {
                    g.unwrap();
                    inner += 1;
                }
                ar.par_for_each(&all, true, |_, _| Ok(())).unwrap();
            }
        }
        tx.send((outer, inner)).unwrap();
    });
    let got = rx.recv_timeout(Duration::from_secs(120)).expect("the nested work hung");
    assert_eq!(got, (40, 40));
}
