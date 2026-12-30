//! Python module `gcompress`: read-only access to gCompress archives.
//!
//! ```python
//! import gcompress
//! ar = gcompress.Archive("gtdb.gcz")
//! fasta = ar.get("GCF_000005845.2")                       # bytes
//! for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
//!     ...
//! t = ar.table("metadata")                                # a stored table of metadata
//! df = t.to_pandas()                                      # or t["column"], t.to_polars()
//! keep = ar.accessions(where="checkm2_completeness >= 95") # SQL, as `--where`
//! counts = ar.sql("SELECT genus, count(*) FROM genomes GROUP BY genus").to_dict()
//! faa = ar.gene_file("GCF_000005845.2", "proteins")     # from stored genes: gff, genes, proteins, transcripts
//! ```
//!
//! Decoding runs on the module's own thread pool with the interpreter lock released. The pool is
//! made again in a child process after `fork` (whose threads do not survive it), and when
//! `set_threads` changes its size.

use gcompress_core::archive::{Archive as Core, GenomeStream, Region, Stream};
use gcompress_core::genes::{Files, Want};
use gcompress_core::table::{format_date, Cell, GenomeView, LoadedTable};
use pyo3::exceptions::{PyIOError, PyKeyError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyString, PyTuple};
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::RecvTimeoutError;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;

fn runtime(e: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
}

/// `caller_gc` is for Prodigal's files; a ValueError for a gene set of another kind.
fn check_caller_gc(core: &gcompress_core::archive::Archive, set: Option<&str>, caller_gc: bool) -> PyResult<()> {
    let set = &core.catalog.gene_sets[core.gene_set(set).map_err(runtime)?];
    if caller_gc && set.profile != gcompress_core::genes::PROFILE_PRODIGAL {
        return Err(PyValueError::new_err(format!("caller_gc applies to Prodigal's files; gene set {} holds {} genes, whose files have no gc_cont", set.name, gcompress_core::genes::profile_name(set.profile))));
    }
    Ok(())
}

/// Which of a genome's gene files a `kind` asks for.
#[derive(Clone, Copy)]
enum Kind {
    Gff,
    Genes,
    Proteins,
    Transcripts,
}

impl Kind {
    fn new(kind: &str) -> PyResult<Kind> {
        match kind {
            "gff" => Ok(Kind::Gff),
            "genes" => Ok(Kind::Genes),
            "proteins" => Ok(Kind::Proteins),
            "transcripts" => Ok(Kind::Transcripts),
            _ => Err(PyValueError::new_err(format!("kind must be gff, genes, proteins or transcripts, not {kind:?}"))),
        }
    }

    fn want(self, caller_gc: bool) -> Want {
        let none = Want { caller_gc, ..Want::NONE };
        match self {
            Kind::Gff => Want { gff: true, ..none },
            Kind::Genes => Want { fna: true, ..none },
            Kind::Proteins => Want { faa: true, ..none },
            Kind::Transcripts => Want { rna: true, ..none },
        }
    }

    fn text(self, f: Files) -> PyResult<String> {
        let text = match self {
            Kind::Gff => f.gff,
            Kind::Genes => f.fna,
            Kind::Proteins => f.faa,
            Kind::Transcripts => f.rna,
        };
        String::from_utf8(text).map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

/// The thread pool: the process it was made in, and the pool (`None` until first used).
struct Pool {
    pid: u32,
    threads: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
}

static POOL: Mutex<Pool> = Mutex::new(Pool { pid: 0, threads: 0, pool: None });

/// The module's thread pool, made on first use and again in a forked child.
fn pool() -> PyResult<Arc<rayon::ThreadPool>> {
    let mut p = POOL.lock().unwrap_or_else(|e| e.into_inner());
    let pid = std::process::id();
    match &p.pool {
        Some(pool) if p.pid == pid => Ok(pool.clone()),
        _ => {
            let pool = Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(p.threads)
                    .thread_name(|i| format!("gcompress-{i}"))
                    .build()
                    .map_err(|e| PyRuntimeError::new_err(format!("starting threads: {e}")))?,
            );
            // a pool made before a fork has no threads in the child: leak it rather than
            // join threads that are not there
            if let Some(old) = p.pool.take() {
                if p.pid != pid {
                    std::mem::forget(old);
                }
            }
            *p = Pool { pid, threads: p.threads, pool: Some(pool.clone()) };
            Ok(pool)
        }
    }
}

/// Run `f` on the module's thread pool without the interpreter lock (on rayon's global pool if
/// no thread can be started). A panic, a bug in gCompress, becomes a RuntimeError, which
/// `except Exception` catches (pyo3's PanicException is not an Exception).
fn work<T: Send>(py: Python<'_>, f: impl FnOnce() -> T + Send) -> PyResult<T> {
    let f = std::panic::AssertUnwindSafe(f);
    let run = move || std::panic::catch_unwind(f);
    let r = match pool() {
        Ok(pool) => py.detach(|| pool.install(run)),
        Err(_) => py.detach(run),
    };
    r.map_err(internal)
}

/// The RuntimeError of a panic.
fn internal(p: Box<dyn std::any::Any + Send>) -> PyErr {
    let what = p.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| p.downcast_ref::<String>().cloned()).unwrap_or_else(|| "a panic".into());
    PyRuntimeError::new_err(format!("internal error in gcompress (please report it): {what}"))
}

/// The stop flag of a query's connection, once it is open.
type StopFlag = OnceLock<Arc<AtomicBool>>;

/// [`work`] for a query, which Ctrl-C stops: the query runs on a thread of its own, and the
/// calling one looks for signals ten times a second. `f` puts its connection's flag in the slot
/// it is given; the exception (KeyboardInterrupt) is raised once the query has ended.
fn query_work<T: Send>(py: Python<'_>, f: impl FnOnce(&StopFlag) -> T + Send) -> PyResult<T> {
    let flag = StopFlag::new();
    let pool = pool().ok();
    let f = std::panic::AssertUnwindSafe(|| f(&flag));
    let run = move || std::panic::catch_unwind(f);
    let mut raised = None;
    let result = std::thread::scope(|s| {
        let (tx, rx) = std::sync::mpsc::channel();
        s.spawn(move || {
            let _ = tx.send(match pool {
                Some(p) => p.install(run),
                None => run(),
            });
        });
        // used by this thread alone; the lock is for `detach`, which takes nothing that is not Sync
        let rx = Mutex::new(rx);
        loop {
            match py.detach(|| rx.lock().unwrap_or_else(|e| e.into_inner()).recv_timeout(Duration::from_millis(100))) {
                Ok(r) => return Some(r),
                Err(RecvTimeoutError::Disconnected) => return None,
                Err(RecvTimeoutError::Timeout) => {
                    if raised.is_none() {
                        raised = py.check_signals().err();
                    }
                    if let (Some(_), Some(stop)) = (&raised, flag.get()) {
                        stop.store(true, Ordering::Relaxed);
                    }
                }
            }
        }
    });
    match (raised, result) {
        (Some(e), _) => Err(e),
        (None, Some(r)) => r.map_err(internal),
        (None, None) => Err(PyRuntimeError::new_err("the query's thread ended")),
    }
}

/// A list of accessions from any iterable of str (a list, a set, a tuple, a pandas column);
/// a single str is refused, as it would be read as its letters.
fn accession_list(obj: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    if obj.is_instance_of::<PyString>() {
        return Err(PyTypeError::new_err("accessions must be a list or set of accessions, not one str"));
    }
    obj.try_iter()?.map(|a| a?.extract::<String>()).collect()
}

/// A row of `Archive.entries`: accession, taxonomy, FASTA bytes, contigs, bases, MD5.
type Entry = (String, String, u64, u32, u64, String);

/// A gCompress archive, opened for reading.
#[pyclass(module = "gcompress", frozen)]
struct Archive {
    /// `None` once closed. A call takes its own reference and lets go of the lock, so `close`
    /// works while other threads are in calls, which then finish.
    open: Mutex<Option<Open>>,
    path: String,
}

struct Open {
    core: Arc<Core>,
    /// The catalogue joined with the tables, loaded on the first query.
    view: Option<Arc<GenomeView>>,
}

impl Archive {
    fn state(&self) -> std::sync::MutexGuard<'_, Option<Open>> {
        self.open.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn core(&self) -> PyResult<Arc<Core>> {
        self.state().as_ref().map(|o| o.core.clone()).ok_or_else(|| PyValueError::new_err(format!("the archive {} is closed", self.path)))
    }

    /// Genome ids of `taxon`; a KeyError, with what it may have meant, if it has none.
    fn taxon_ids(&self, taxon: &str) -> PyResult<Vec<u32>> {
        let core = self.core()?;
        let c = &core.catalog;
        let ids = c.genomes_in_taxon(taxon);
        if ids.is_empty() {
            return Err(PyKeyError::new_err(c.taxon_miss(taxon)));
        }
        Ok(ids)
    }

    /// Genome ids of `accessions`; a KeyError naming those not in the archive, with what they
    /// may have meant.
    fn accession_ids(&self, accessions: &[String]) -> PyResult<Vec<u32>> {
        let core = self.core()?;
        let (ids, missing) = core.resolve_accessions(accessions.iter().map(|s| s.as_str()));
        if !missing.is_empty() {
            return Err(PyKeyError::new_err(core.catalog.accession_misses(&missing).join("; ")));
        }
        Ok(ids)
    }

    fn id(&self, accession: &str) -> PyResult<u32> {
        let core = self.core()?;
        core.lookup(&[accession])[0].ok_or_else(|| {
            let near = core.catalog.suggest_accessions(&[accession]).remove(0);
            PyKeyError::new_err(format!("accession not in the archive: {accession}{}", gcompress_core::catalog::did_you_mean(&near, 0)))
        })
    }

    fn view(&self, py: Python<'_>) -> PyResult<Arc<GenomeView>> {
        if let Some(v) = self.state().as_ref().and_then(|o| o.view.clone()) {
            return Ok(v);
        }
        let core = self.core()?;
        let v = Arc::new(work(py, || GenomeView::new(core))?.map_err(runtime)?);
        // another thread may have loaded it, or closed the archive, in the meantime
        Ok(match self.state().as_mut() {
            Some(o) => o.view.get_or_insert(v).clone(),
            None => v,
        })
    }

    /// Those of `ids` (all when `None`) that are representative genomes; a ValueError when the
    /// archive does not say which are.
    fn representatives_of(&self, ids: Option<Vec<u32>>) -> PyResult<Vec<u32>> {
        let core = self.core()?;
        let c = &core.catalog;
        if !c.has_representatives() {
            return Err(PyValueError::new_err("the archive does not say which genomes are representatives; `gcompress append ARCHIVE --representatives FILE` stores it"));
        }
        let mut ids = ids.unwrap_or_else(|| (0..c.genomes.len() as u32).collect());
        ids.retain(|&id| c.genomes[id as usize].representative);
        Ok(ids)
    }

    /// The genomes of `taxon` and `accessions` (all when neither is given), then those of them
    /// that `representatives` and `where_` keep.
    fn selected(&self, py: Python<'_>, taxon: Option<&str>, accessions: Option<&Bound<'_, PyAny>>, where_: Option<&str>, representatives: bool) -> PyResult<Vec<u32>> {
        let mut ids: Vec<u32> = Vec::new();
        if taxon.is_none() && accessions.is_none() {
            ids.extend(0..self.core()?.catalog.genomes.len() as u32);
        }
        if let Some(t) = taxon {
            ids.extend(self.taxon_ids(t)?);
        }
        if let Some(list) = accessions {
            ids.extend(self.accession_ids(&accession_list(list)?)?);
        }
        ids.sort_unstable();
        ids.dedup();
        if representatives {
            ids = self.representatives_of(Some(ids))?;
        }
        match where_ {
            Some(w) => self.ids_where(py, Some(ids), w),
            None => Ok(ids),
        }
    }

    /// The genomes of `ids` (all when `None`) for which the SQL expression `expr` is true.
    fn ids_where(&self, py: Python<'_>, ids: Option<Vec<u32>>, expr: &str) -> PyResult<Vec<u32>> {
        let view = self.view(py)?;
        let mut found = query_work(py, |stop| {
            let sql = gcompress_core::sql::Sql::open(view, ids)?;
            let _ = stop.set(sql.cancel_flag());
            sql.ids_where(expr)
        })?
        .map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
        found.sort_unstable();
        Ok(found)
    }
}

fn cell_to_py(py: Python<'_>, c: Cell) -> PyResult<Py<PyAny>> {
    Ok(match c {
        Cell::Null => py.None(),
        Cell::Int(v) => v.into_pyobject(py)?.into_any().unbind(),
        Cell::Real(v) => v.into_pyobject(py)?.into_any().unbind(),
        Cell::Bool(b) => b.into_pyobject(py)?.to_owned().into_any().unbind(),
        Cell::Date(d) => PyString::new(py, &format_date(d)).into_any().unbind(),
        Cell::Text(s) => PyString::new(py, s).into_any().unbind(),
        Cell::Owned(s) => PyString::new(py, &s).into_any().unbind(),
    })
}

/// A value of an SQL result.
enum SqlValue {
    Null,
    Int(i64),
    Real(f64),
    Text(String),
    Blob(Vec<u8>),
}

enum TableData {
    Stored(Arc<LoadedTable>),
    /// Columns of an SQL result.
    Result(Vec<Vec<SqlValue>>),
}

/// A table of columns by name, each a list: a stored table (`Archive.table`) or the result of
/// a query (`Archive.sql`). Columns are converted to Python values when asked for.
#[pyclass(module = "gcompress")]
struct Table {
    names: Vec<String>,
    rows: usize,
    data: TableData,
    label: String,
}

impl Table {
    fn position(&self, name: &str) -> PyResult<usize> {
        self.names.iter().position(|n| n == name).ok_or_else(|| PyKeyError::new_err(format!("no column {name:?} in {}", self.label)))
    }

    fn column_list(&self, py: Python<'_>, i: usize) -> PyResult<Vec<Py<PyAny>>> {
        match &self.data {
            TableData::Stored(t) => {
                let c = work(py, || t.column(i))?.map_err(runtime)?;
                // one str per distinct value, shared by its rows
                if let gcompress_core::table::Values::Text(strings, idx) = &c.values {
                    let mut made: Vec<Option<Py<PyAny>>> = (0..strings.len()).map(|_| None).collect();
                    return Ok(t
                        .live_rows()
                        .iter()
                        .map(|&r| r as usize)
                        .map(|r| {
                            if c.is_null(r) {
                                return py.None();
                            }
                            let k = idx[r] as usize;
                            made[k].get_or_insert_with(|| PyString::new(py, strings.get(k)).into_any().unbind()).clone_ref(py)
                        })
                        .collect());
                }
                t.live_rows().iter().map(|&r| cell_to_py(py, c.cell(r as usize))).collect()
            }
            TableData::Result(cols) => cols[i]
                .iter()
                .map(|v| {
                    Ok(match v {
                        SqlValue::Null => py.None(),
                        SqlValue::Int(x) => x.into_pyobject(py)?.into_any().unbind(),
                        SqlValue::Real(x) => x.into_pyobject(py)?.into_any().unbind(),
                        SqlValue::Text(x) => PyString::new(py, x).into_any().unbind(),
                        SqlValue::Blob(x) => PyBytes::new(py, x).into_any().unbind(),
                    })
                })
                .collect(),
        }
    }

    fn dict<'py>(&self, py: Python<'py>, columns: Option<Vec<String>>) -> PyResult<Bound<'py, PyDict>> {
        let idx: Vec<usize> = match columns {
            Some(c) => c.iter().map(|n| self.position(n)).collect::<PyResult<_>>()?,
            None => (0..self.names.len()).collect(),
        };
        if let TableData::Stored(t) = &self.data {
            work(py, || t.preload(&idx))?.map_err(runtime)?;
        }
        let d = PyDict::new(py);
        for i in idx {
            d.set_item(&self.names[i], self.column_list(py, i)?)?;
        }
        Ok(d)
    }
}

#[pymethods]
impl Table {
    /// Column names.
    #[getter]
    fn columns(&self) -> Vec<String> {
        self.names.clone()
    }

    fn __len__(&self) -> usize {
        self.rows
    }

    fn __contains__(&self, name: &str) -> bool {
        self.names.iter().any(|n| n == name)
    }

    /// A column as a list: int, float, bool, str (dates as "YYYY-MM-DD") or None.
    fn __getitem__(&self, py: Python<'_>, name: &str) -> PyResult<Vec<Py<PyAny>>> {
        let i = self.position(name)?;
        self.column_list(py, i)
    }

    fn __repr__(&self) -> String {
        format!("gcompress.Table({}, {} rows, {} columns)", self.label, self.rows, self.names.len())
    }

    /// The columns (all, or those named) as a dict of lists.
    #[pyo3(signature = (columns=None))]
    fn to_dict<'py>(&self, py: Python<'py>, columns: Option<Vec<String>>) -> PyResult<Bound<'py, PyDict>> {
        self.dict(py, columns)
    }

    /// A pandas DataFrame of the columns (all, or those named). Needs pandas.
    #[pyo3(signature = (columns=None))]
    fn to_pandas(&self, py: Python<'_>, columns: Option<Vec<String>>) -> PyResult<Py<PyAny>> {
        let d = self.dict(py, columns)?;
        Ok(py.import("pandas")?.getattr("DataFrame")?.call1((d,))?.unbind())
    }

    /// A polars DataFrame of the columns (all, or those named). Needs polars.
    #[pyo3(signature = (columns=None))]
    fn to_polars(&self, py: Python<'_>, columns: Option<Vec<String>>) -> PyResult<Py<PyAny>> {
        let d = self.dict(py, columns)?;
        Ok(py.import("polars")?.getattr("DataFrame")?.call1((d,))?.unbind())
    }
}

#[pymethods]
impl Archive {
    /// Open `path` (a str or a path-like object). `max_memory` (bytes) limits how many packs are decoded at once by their
    /// estimated memory: by default 80% of the memory available to the process (its control
    /// group's limit, under Slurm or systemd, if lower than the machine's free memory), as on
    /// the command line; 0 sets no limit.
    #[new]
    #[pyo3(signature = (path, max_memory=None))]
    fn new(py: Python<'_>, path: std::path::PathBuf, max_memory: Option<u64>) -> PyResult<Self> {
        // reading the catalogue runs on the thread pool too
        let mut ar = work(py, || Core::open(&path))?.map_err(|e| PyIOError::new_err(format!("{e:#}")))?;
        ar.max_memory = match max_memory {
            None => gcompress_core::sysmem::default_budget(),
            Some(m) => Some(m).filter(|&m| m > 0),
        };
        Ok(Archive { open: Mutex::new(Some(Open { core: Arc::new(ar), view: None })), path: path.display().to_string() })
    }

    fn __len__(&self) -> PyResult<usize> {
        Ok(self.core()?.catalog.genomes.len())
    }

    fn __contains__(&self, accession: &str) -> PyResult<bool> {
        Ok(self.core()?.lookup(&[accession])[0].is_some())
    }

    fn __repr__(&self) -> String {
        match self.core() {
            Ok(c) => format!("gcompress.Archive({:?}, {} genomes)", self.path, c.catalog.genomes.len()),
            Err(_) => format!("gcompress.Archive({:?}, closed)", self.path),
        }
    }

    /// Close the archive: its file and catalogue are let go of (an iterator from `genomes()`
    /// keeps them until it ends, and so does a call that another thread is in). Any later call
    /// raises ValueError. Closing twice is allowed.
    fn close(&self) {
        // taken out first, so that the lock is not held while the archive is dropped
        let open = self.state().take();
        drop(open);
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        slf.core()?;
        Ok(slf)
    }

    /// `with gcompress.Archive(path) as ar:` closes the archive at the end of the block.
    #[pyo3(signature = (*_args))]
    fn __exit__(&self, _args: &Bound<'_, PyTuple>) -> bool {
        self.close();
        false
    }

    /// Key/value pairs recorded with `build --meta` or `append --meta`.
    #[getter]
    fn metadata(&self) -> PyResult<HashMap<String, String>> {
        Ok(self.core()?.catalog.meta.iter().cloned().collect())
    }

    /// Accessions of all genomes, or of those in `taxon` (e.g. "g__Escherichia"), and of
    /// those for which the SQL expression `where` is true (as `--where`: any column of the
    /// catalogue or of the archive's tables, e.g. "checkm2_completeness >= 95"). With
    /// `representatives`, only the representative genomes among them; a ValueError if the
    /// archive does not say which these are.
    #[pyo3(signature = (taxon=None, r#where=None, representatives=false))]
    fn accessions(&self, py: Python<'_>, taxon: Option<&str>, r#where: Option<&str>, representatives: bool) -> PyResult<Vec<String>> {
        let core = self.core()?;
        let c = &core.catalog;
        let mut ids: Option<Vec<u32>> = taxon.map(|t| self.taxon_ids(t)).transpose()?;
        if representatives {
            ids = Some(self.representatives_of(ids)?);
        }
        if let Some(w) = r#where {
            ids = Some(self.ids_where(py, ids, w)?);
        }
        Ok(match ids {
            Some(ids) => ids.into_iter().map(|id| c.genomes[id as usize].accession.clone()).collect(),
            None => c.genomes.iter().map(|g| g.accession.clone()).collect(),
        })
    }

    /// Whether the archive says which genomes are representative genomes.
    #[getter]
    fn has_representatives(&self) -> PyResult<bool> {
        Ok(self.core()?.catalog.has_representatives())
    }

    /// Names of the tables of metadata in the archive.
    #[getter]
    fn tables(&self) -> PyResult<Vec<String>> {
        Ok(self.core()?.catalog.tables.iter().map(|t| t.name.clone()).collect())
    }

    /// A stored table of metadata, by name. Its columns are decoded when first used.
    fn table(&self, py: Python<'_>, name: &str) -> PyResult<Table> {
        let core = self.core()?;
        let Some(e) = core.catalog.tables.iter().find(|t| t.name == name) else {
            return Err(PyKeyError::new_err(format!("no table {name:?} (tables: {})", self.tables()?.join(", "))));
        };
        let t = work(py, || LoadedTable::load(&core, e))?.map_err(runtime)?;
        Ok(Table { names: t.names(), rows: t.live_rows().len(), label: format!("table {name}"), data: TableData::Stored(Arc::new(t)) })
    }

    /// Run an SQL query: `genomes` has a row per genome with the catalogue's columns and every
    /// table's, and each table is there by its own name. Returns a Table of the result.
    /// `timeout` (seconds) stops a query that runs longer.
    #[pyo3(signature = (query, timeout=None))]
    fn sql(&self, py: Python<'_>, query: &str, timeout: Option<f64>) -> PyResult<Table> {
        let view = self.view(py)?;
        let timeout = timeout.map(|t| if t.is_finite() && t > 0.0 && t < 1e9 { Ok(std::time::Duration::from_secs_f64(t)) } else { Err(PyValueError::new_err("timeout must be a number of seconds greater than 0")) }).transpose()?;
        let (names, cols) = query_work(py, |stop| -> anyhow::Result<(Vec<String>, Vec<Vec<SqlValue>>)> {
                let mut sql = gcompress_core::sql::Sql::open(view, None)?;
                sql.set_timeout(timeout);
                let _ = stop.set(sql.cancel_flag());
                let mut names = Vec::new();
                let mut cols: Vec<Vec<SqlValue>> = Vec::new();
                sql.query(
                    query,
                    |n| {
                        names = n.to_vec();
                        Ok(())
                    },
                    |row| {
                        use gcompress_core::sql::ValueRef;
                        cols.resize_with(row.as_ref().column_count(), Vec::new);
                        for (i, col) in cols.iter_mut().enumerate() {
                            col.push(match row.get_ref(i)? {
                                ValueRef::Null => SqlValue::Null,
                                ValueRef::Integer(x) => SqlValue::Int(x),
                                ValueRef::Real(x) => SqlValue::Real(x),
                                ValueRef::Text(t) => SqlValue::Text(String::from_utf8_lossy(t).into_owned()),
                                ValueRef::Blob(b) => SqlValue::Blob(b.to_vec()),
                            });
                        }
                        Ok(())
                    },
                )?;
                cols.resize_with(names.len(), Vec::new);
                Ok((names, cols))
            })?
            .map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
        // `a.accession, b.accession`: a dict or a data frame would keep only the last
        let mut names = names;
        for i in 1..names.len() {
            if names[..i].contains(&names[i]) {
                let k = (2..).find(|k| !names.contains(&format!("{}_{k}", names[i]))).unwrap_or(2);
                names[i] = format!("{}_{k}", names[i]);
            }
        }
        let rows = cols.first().map_or(0, |c| c.len());
        Ok(Table { names, rows, label: "query result".into(), data: TableData::Result(cols) })
    }

    /// One tuple per genome (all, or those in `taxon`): accession, taxonomy, size of the
    /// FASTA file in bytes, number of contigs, number of bases, MD5 of the file (hex). With
    /// `representatives`, only the representative genomes, as for `accessions`.
    #[pyo3(signature = (taxon=None, representatives=false))]
    fn entries(&self, taxon: Option<&str>, representatives: bool) -> PyResult<Vec<Entry>> {
        let core = self.core()?;
        let c = &core.catalog;
        let ids = taxon.map(|t| self.taxon_ids(t)).transpose()?;
        let ids: Vec<u32> = match representatives {
            true => self.representatives_of(ids)?,
            false => ids.unwrap_or_else(|| (0..c.genomes.len() as u32).collect()),
        };
        Ok(ids
            .into_iter()
            .map(|id| {
                let g = &c.genomes[id as usize];
                let md5 = gcompress_core::md5mb::hex(&g.md5);
                (g.accession.clone(), c.taxa[g.taxon as usize].clone(), g.raw_size, g.n_records, g.seq_len, md5)
            })
            .collect())
    }

    /// Names of the gene sets in the archive.
    #[getter]
    fn gene_sets(&self) -> PyResult<Vec<String>> {
        Ok(self.core()?.catalog.gene_sets.iter().map(|s| s.name.clone()).collect())
    }

    /// One of a genome's gene files as text, rebuilt from its stored genes and its sequence:
    /// "gff" (the caller's GFF: Prodigal's, or NCBI's for a set of the ncbi profile), "genes"
    /// (gene FASTA), "proteins" (protein FASTA) or "transcripts" (the RNAs of the GFF, spliced;
    /// an error for Prodigal's genes). `set` names the gene set when the archive has several. With `caller_gc`, each gene's gc_cont is the gene caller's value, as in
    /// Prodigal's own files, not the GC of the gene itself; a ValueError for other sets.
    #[pyo3(signature = (accession, kind="proteins", set=None, caller_gc=false))]
    fn gene_file(&self, py: Python<'_>, accession: &str, kind: &str, set: Option<&str>, caller_gc: bool) -> PyResult<String> {
        let kind = Kind::new(kind)?;
        self.id(accession)?;
        let core = self.core()?;
        check_caller_gc(&core, set, caller_gc)?;
        let f = work(py, || core.gene_files(accession, set, kind.want(caller_gc)))?.map_err(runtime)?;
        kind.text(f)
    }

    /// Gene files of many genomes at once, as a dict from accession to text: `kind`, `set` and
    /// `caller_gc` as for `gene_file`. Each pack is decoded once, and the packs in parallel,
    /// where `gene_file` decodes a genome's pack on every call. Genomes without genes in the
    /// set are left out. Every file is held in memory until the call returns.
    #[pyo3(signature = (accessions, kind="proteins", set=None, caller_gc=false))]
    fn gene_files(&self, py: Python<'_>, accessions: &Bound<'_, PyAny>, kind: &str, set: Option<&str>, caller_gc: bool) -> PyResult<HashMap<String, String>> {
        let kind = Kind::new(kind)?;
        let ids = self.accession_ids(&accession_list(accessions)?)?;
        let core = self.core()?;
        check_caller_gc(&core, set, caller_gc)?;
        let files = work(py, || core.gene_files_of(&ids, set, kind.want(caller_gc)))?.map_err(runtime)?;
        files.into_iter().map(|(acc, f)| Ok((acc, kind.text(f)?))).collect()
    }

    /// Iterate over gene files as (accession, text), one genome at a time, so that a selection
    /// of any size can be read: `gene_files` holds them all. `kind`, `set` and `caller_gc` are as for
    /// `gene_file`; the genomes are selected as for `genomes`, every genome when nothing is
    /// given. They arrive in no particular order, without those that have no genes in the
    /// set. With `verify`, each genome is checked against its MD5, and its genes against their
    /// checksum.
    #[pyo3(signature = (accessions=None, kind="proteins", set=None, caller_gc=false, taxon=None, r#where=None, representatives=false, verify=false))]
    #[allow(clippy::too_many_arguments)]
    fn iter_gene_files(
        &self,
        py: Python<'_>,
        accessions: Option<&Bound<'_, PyAny>>,
        kind: &str,
        set: Option<&str>,
        caller_gc: bool,
        taxon: Option<&str>,
        r#where: Option<&str>,
        representatives: bool,
        verify: bool,
    ) -> PyResult<GeneFileIter> {
        let kind = Kind::new(kind)?;
        let core = self.core()?;
        check_caller_gc(&core, set, caller_gc)?;
        let ids = self.selected(py, taxon, accessions, r#where, representatives)?;
        let stream = work(py, || core.stream_gene_files(ids, set, kind.want(caller_gc), verify))?.map_err(runtime)?;
        Ok(GeneFileIter { stream: Mutex::new(stream), pid: std::process::id(), kind })
    }

    /// Taxonomy of a genome: its lineage as the archive was given it (may be empty).
    fn taxonomy(&self, accession: &str) -> PyResult<String> {
        let core = self.core()?;
        let c = &core.catalog;
        Ok(c.taxa[c.genomes[self.id(accession)? as usize].taxon as usize].clone())
    }

    /// The FASTA file of one genome as bytes, exactly as it was added.
    fn get<'py>(&self, py: Python<'py>, accession: &str) -> PyResult<Bound<'py, PyBytes>> {
        self.id(accession)?;
        let core = self.core()?;
        let data = work(py, || core.genome(accession))?.map_err(runtime)?;
        Ok(PyBytes::new(py, &data))
    }

    /// Iterate over genomes as (accession, taxonomy, fasta bytes): those in `taxon`, those
    /// listed in `accessions`, both, or every genome when neither is given; then only those
    /// for which the SQL expression `where` is true, and with `representatives` only the
    /// representative genomes, as for `accessions`. Genomes arrive in no particular order.
    /// With `verify`, each is checked against its MD5.
    #[pyo3(signature = (taxon=None, accessions=None, r#where=None, verify=false, representatives=false))]
    fn genomes(&self, py: Python<'_>, taxon: Option<&str>, accessions: Option<&Bound<'_, PyAny>>, r#where: Option<&str>, verify: bool, representatives: bool) -> PyResult<GenomeIter> {
        let core = self.core()?;
        let ids = self.selected(py, taxon, accessions, r#where, representatives)?;
        let stream = work(py, move || core.stream(ids, verify))?;
        Ok(GenomeIter { stream: Mutex::new(stream), pid: std::process::id() })
    }

    /// The contigs of a genome as (name, length, description), without decoding sequence.
    fn contigs(&self, py: Python<'_>, accession: &str) -> PyResult<Vec<(String, u64, String)>> {
        let core = self.core()?;
        let g = &core.catalog.genomes[self.id(accession)? as usize];
        let index = work(py, || core.read_pack_index(g.pack))?.map_err(runtime)?;
        let Some(contigs) = index.contigs(g.index as usize).map_err(runtime)? else {
            return Err(PyValueError::new_err(format!("{accession} is stored verbatim (its file is not FASTA) and has no contigs")));
        };
        Ok(contigs.iter().map(|c| (String::from_utf8_lossy(c.name()).into_owned(), c.len, String::from_utf8_lossy(c.description()).into_owned())).collect())
    }

    /// The sequence of a contig, or of positions `start` to `end` of it (counted from 1, both
    /// included), as a string without line breaks.
    #[pyo3(signature = (accession, contig, start=None, end=None))]
    fn fetch(&self, py: Python<'_>, accession: &str, contig: &str, start: Option<u64>, end: Option<u64>) -> PyResult<String> {
        self.id(accession)?;
        let range = match (start, end) {
            (None, None) => None,
            (Some(a), Some(b)) if a >= 1 && a <= b => Some((a, b)),
            (Some(_), Some(_)) => return Err(PyValueError::new_err("positions start at 1 and start must not exceed end")),
            _ => return Err(PyValueError::new_err("give both start and end, or neither")),
        };
        let region = Region { accession: accession.to_string(), contig: contig.to_string(), range };
        let core = self.core()?;
        let seq = work(py, || core.fetch_regions(&[region]).remove(0))?.map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
        String::from_utf8(seq.seq).map_err(|_| PyValueError::new_err("the sequence is not text"))
    }

    /// Many sequences at once, as for `fetch`: `regions` is a list of (accession, contig) or
    /// (accession, contig, start, end) tuples, and the result a list of strings in the same
    /// order. Each pack is decoded once, and the packs in parallel.
    fn fetch_regions(&self, py: Python<'_>, regions: Vec<Bound<'_, PyTuple>>) -> PyResult<Vec<String>> {
        let mut rs = Vec::with_capacity(regions.len());
        for t in &regions {
            let range = match t.len() {
                2 => None,
                4 => {
                    let (a, b): (u64, u64) = (t.get_item(2)?.extract()?, t.get_item(3)?.extract()?);
                    if a < 1 || a > b {
                        return Err(PyValueError::new_err("positions start at 1 and start must not exceed end"));
                    }
                    Some((a, b))
                }
                _ => return Err(PyValueError::new_err("a region is (accession, contig) or (accession, contig, start, end)")),
            };
            rs.push(Region { accession: t.get_item(0)?.extract()?, contig: t.get_item(1)?.extract()?, range });
        }
        self.accession_ids(&rs.iter().map(|r| r.accession.clone()).collect::<Vec<_>>())?;
        let core = self.core()?;
        let seqs = work(py, || core.fetch_regions(&rs))?;
        seqs.into_iter()
            .zip(&rs)
            .map(|(s, r)| {
                let s = s.map_err(|e| PyValueError::new_err(format!("{} {}: {e:#}", r.accession, r.contig)))?;
                String::from_utf8(s.seq).map_err(|_| PyValueError::new_err("the sequence is not text"))
            })
            .collect()
    }
}

/// The next item of a stream that process `pid` made.
fn next_of<T: Send>(py: Python<'_>, stream: &Mutex<Stream<T>>, pid: u32) -> PyResult<Option<T>> {
    if pid != std::process::id() {
        return Err(PyRuntimeError::new_err("this iterator was made before the process forked; make it in the child"));
    }
    // waiting for the next genome must not hold the interpreter lock, nor a thread of the
    // pool, which other calls may need: the stream has threads of its own
    let next = std::panic::AssertUnwindSafe(|| stream.lock().unwrap_or_else(|e| e.into_inner()).next());
    py.detach(move || std::panic::catch_unwind(next)).map_err(internal)?.transpose().map_err(runtime)
}

/// Iterator returned by `Archive.genomes`.
#[pyclass(module = "gcompress")]
struct GenomeIter {
    stream: Mutex<GenomeStream>,
    /// The process whose threads decode it.
    pid: u32,
}

#[pymethods]
impl GenomeIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<(String, String, Bound<'py, PyBytes>)>> {
        Ok(next_of(py, &self.stream, self.pid)?.map(|g| (g.accession, g.taxonomy, PyBytes::new(py, &g.fasta))))
    }
}

/// Iterator returned by `Archive.iter_gene_files`.
#[pyclass(module = "gcompress")]
struct GeneFileIter {
    stream: Mutex<Stream<(String, Files)>>,
    /// The process whose threads decode it.
    pid: u32,
    kind: Kind,
}

#[pymethods]
impl GeneFileIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<(String, String)>> {
        next_of(py, &self.stream, self.pid)?.map(|(accession, files)| Ok((accession, self.kind.text(files)?))).transpose()
    }
}

/// Number of decoding threads (0, the default: all cores). It applies from the next call; an
/// iterator from `genomes()` keeps the threads it started with. Returns True.
#[pyfunction]
fn set_threads(n: usize) -> bool {
    let mut p = POOL.lock().unwrap_or_else(|e| e.into_inner());
    if p.threads != n {
        p.threads = n;
        // as in `pool`: threads made before a fork cannot be joined in the child
        if let Some(old) = p.pool.take().filter(|_| p.pid != std::process::id()) {
            std::mem::forget(old);
        }
    }
    true
}

#[pymodule]
fn gcompress(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Archive>()?;
    m.add_class::<GenomeIter>()?;
    m.add_class::<GeneFileIter>()?;
    m.add_class::<Table>()?;
    m.add_function(wrap_pyfunction!(set_threads, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
