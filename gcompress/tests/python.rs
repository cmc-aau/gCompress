//! The Python module's own test (python/tests/test_gcompress.py), on the format fixture, when
//! `GCOMPRESS_PYTHON` names an interpreter that has the module installed (review U12):
//!
//!     (cd python && maturin develop --release)
//!     GCOMPRESS_PYTHON=$VIRTUAL_ENV/bin/python cargo test --release --test python
//!
//! Without it the test says so and passes: the module is built apart from this crate.

#[test]
fn python_module_against_the_cli() {
    let Some(python) = std::env::var_os("GCOMPRESS_PYTHON") else {
        eprintln!("GCOMPRESS_PYTHON is not set: the Python module is not tested");
        return;
    };
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let out = std::process::Command::new(python)
        .arg(dir.join("python/tests/test_gcompress.py"))
        .arg(dir.join("tests/data/fixture.gcz"))
        .arg(env!("CARGO_BIN_EXE_gcompress"))
        .output()
        .expect("running the interpreter of GCOMPRESS_PYTHON");
    assert!(out.status.success(), "the Python module's test failed:\n{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    print!("{}", String::from_utf8_lossy(&out.stdout));
}
