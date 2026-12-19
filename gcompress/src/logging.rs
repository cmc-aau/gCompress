//! Logging as in gDecorate: `[2026-12-19 12:30:05] INFO: message` on stderr, through log4rs.
//! Lines are written with any progress bar on screen cleared first (see `gcompress::progress`).

use log::LevelFilter;
use log4rs::append::console::{ConsoleAppender, Target};
use log4rs::append::Append;
use log4rs::config::{Appender, Config, Root};
use log4rs::encode::pattern::PatternEncoder;
use log4rs::filter::threshold::ThresholdFilter;

/// Writes to stderr with the progress bar, if one is on screen, cleared for the line.
#[derive(Debug)]
struct AroundProgress(ConsoleAppender);

impl Append for AroundProgress {
    fn append(&self, record: &log::Record) -> anyhow::Result<()> {
        gcompress::progress::suspend(|| self.0.append(record))
    }

    fn flush(&self) {
        self.0.flush()
    }
}

/// Configure the logger to write messages at `level` and above to stderr.
pub fn setup_logger(level: LevelFilter) -> anyhow::Result<()> {
    let pattern = "[{d(%Y-%m-%d %H:%M:%S)}] {h({l})}: {m}{n}";
    let stderr = ConsoleAppender::builder().encoder(Box::new(PatternEncoder::new(pattern))).target(Target::Stderr).build();
    let config = Config::builder()
        .appender(Appender::builder().filter(Box::new(ThresholdFilter::new(level))).build("stderr", Box::new(AroundProgress(stderr))))
        .build(Root::builder().appender("stderr").build(level))?;
    log4rs::init_config(config)?;
    Ok(())
}
