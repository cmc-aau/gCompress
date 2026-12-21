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
//! faa = ar.gene_file("GCF_000005845.2", "proteins")     # from stored genes: gff, genes, proteins
//! ```
//!
//! Decoding runs on the module's own thread pool with the interpreter lock released. The pool is
//! made again in a child process after `fork` (whose threads do not survive it), and when
//! `set_threads` changes its size.

use gcompress_core::archive::{Archive as Core, GenomeStream, Region};
use gcompress_core::table::{format_date, Cell, GenomeView, LoadedTable};
use pyo3::exceptions::{PyIOError, PyKeyError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyString, PyTuple};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

fn runtime(e: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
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
/// no thread can be started).
fn work<T: Send>(py: Python<'_>, f: impl FnOnce() -> T + Send) -> T {
    match pool() {
        Ok(pool) => py.detach(|| pool.install(f)),
        Err(_) => py.detach(f),
    }
}

/// A gCompress archive, opened for reading.
#[pyclass(module = "gcompress")]
struct Archive {
    inner: Arc<Core>,
    path: String,
    /// The catalogue joined with the tables, loaded on the first query.
    view: OnceLock<Arc<GenomeView>>,
}

impl Archive {
    fn id(&self, accession: &str) -> PyResult<u32> {
        self.inner.lookup(&[accession])[0].ok_or_else(|| PyKeyError::new_err(format!("accession not in archive: {accession}")))
    }

    fn view(&self, py: Python<'_>) -> PyResult<Arc<GenomeView>> {
        if let Some(v) = self.view.get() {
            return Ok(v.clone());
        }
        let v = work(py, || GenomeView::new(self.inner.clone())).map_err(runtime)?;
        Ok(self.view.get_or_init(|| Arc::new(v)).clone())
    }

    /// The genomes of `ids` (all when `None`) for which the SQL expression `expr` is true.
    fn ids_where(&self, py: Python<'_>, ids: Option<Vec<u32>>, expr: &str) -> PyResult<Vec<u32>> {
        let view = self.view(py)?;
        let mut found = work(py, || gcompress_core::sql::Sql::open(view, ids).and_then(|s| s.ids_where(expr))).map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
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
                let c = work(py, || t.column(i)).map_err(runtime)?;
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
            work(py, || t.preload(&idx)).map_err(runtime)?;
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
    /// estimated memory; by default a pack is decoded on every thread.
    #[new]
    #[pyo3(signature = (path, max_memory=None))]
    fn new(py: Python<'_>, path: std::path::PathBuf, max_memory: Option<u64>) -> PyResult<Self> {
        // reading the catalogue runs on the thread pool too
        let mut ar = work(py, || Core::open(&path)).map_err(|e| PyIOError::new_err(format!("{e:#}")))?;
        ar.max_memory = max_memory.filter(|&m| m > 0);
        Ok(Archive { inner: Arc::new(ar), path: path.display().to_string(), view: OnceLock::new() })
    }

    fn __len__(&self) -> usize {
        self.inner.catalog.genomes.len()
    }

    fn __contains__(&self, accession: &str) -> bool {
        self.inner.lookup(&[accession])[0].is_some()
    }

    fn __repr__(&self) -> String {
        format!("gcompress.Archive({:?}, {} genomes)", self.path, self.inner.catalog.genomes.len())
    }

    /// Key/value pairs recorded with `build --meta` or `append --meta`.
    #[getter]
    fn metadata(&self) -> HashMap<String, String> {
        self.inner.catalog.meta.iter().cloned().collect()
    }

    /// Accessions of all genomes, or of those in `taxon` (e.g. "g__Escherichia"), and of
    /// those for which the SQL expression `where` is true (as `--where`: any column of the
    /// catalogue or of the archive's tables, e.g. "checkm2_completeness >= 95").
    #[pyo3(signature = (taxon=None, r#where=None))]
    fn accessions(&self, py: Python<'_>, taxon: Option<&str>, r#where: Option<&str>) -> PyResult<Vec<String>> {
        let c = &self.inner.catalog;
        let mut ids: Option<Vec<u32>> = taxon.map(|t| c.genomes_in_taxon(t));
        if let Some(w) = r#where {
            ids = Some(self.ids_where(py, ids, w)?);
        }
        Ok(match ids {
            Some(ids) => ids.into_iter().map(|id| c.genomes[id as usize].accession.clone()).collect(),
            None => c.genomes.iter().map(|g| g.accession.clone()).collect(),
        })
    }

    /// Names of the tables of metadata in the archive.
    #[getter]
    fn tables(&self) -> Vec<String> {
        self.inner.catalog.tables.iter().map(|t| t.name.clone()).collect()
    }

    /// A stored table of metadata, by name. Its columns are decoded when first used.
    fn table(&self, py: Python<'_>, name: &str) -> PyResult<Table> {
        let Some(e) = self.inner.catalog.tables.iter().find(|t| t.name == name) else {
            return Err(PyKeyError::new_err(format!("no table {name:?} (tables: {})", self.tables().join(", "))));
        };
        let t = work(py, || LoadedTable::load(&self.inner, e)).map_err(runtime)?;
        Ok(Table { names: t.names(), rows: t.live_rows().len(), label: format!("table {name}"), data: TableData::Stored(Arc::new(t)) })
    }

    /// Run an SQL query: `genomes` has a row per genome with the catalogue's columns and every
    /// table's, and each table is there by its own name. Returns a Table of the result.
    fn sql(&self, py: Python<'_>, query: &str) -> PyResult<Table> {
        let view = self.view(py)?;
        let (names, cols) = work(py, || -> anyhow::Result<(Vec<String>, Vec<Vec<SqlValue>>)> {
                let sql = gcompress_core::sql::Sql::open(view, None)?;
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
            })
            .map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
        let rows = cols.first().map_or(0, |c| c.len());
        Ok(Table { names, rows, label: "query result".into(), data: TableData::Result(cols) })
    }

    /// One tuple per genome (all, or those in `taxon`): accession, taxonomy, size of the
    /// FASTA file in bytes, number of contigs, number of bases, MD5 of the file (hex).
    #[pyo3(signature = (taxon=None))]
    fn entries(&self, taxon: Option<&str>) -> Vec<(String, String, u64, u32, u64, String)> {
        let c = &self.inner.catalog;
        let ids: Vec<u32> = match taxon {
            Some(t) => c.genomes_in_taxon(t),
            None => (0..c.genomes.len() as u32).collect(),
        };
        ids.into_iter()
            .map(|id| {
                let g = &c.genomes[id as usize];
                let md5: String = g.md5.iter().map(|b| format!("{b:02x}")).collect();
                (g.accession.clone(), c.taxa[g.taxon as usize].clone(), g.raw_size, g.n_records, g.seq_len, md5)
            })
            .collect()
    }

    /// Names of the gene sets in the archive.
    #[getter]
    fn gene_sets(&self) -> Vec<String> {
        self.inner.catalog.gene_sets.iter().map(|s| s.name.clone()).collect()
    }

    /// One of a genome's gene files as text, rebuilt from its stored genes and its sequence:
    /// "gff" (the caller's GFF: Prodigal's, or NCBI's for a set of the ncbi profile), "genes"
    /// (gene FASTA) or "proteins" (protein FASTA). `set` names the gene set when the archive
    /// has several. With `caller_gc`, each gene's gc_cont is the gene caller's value, as in
    /// Prodigal's own files, not the GC of the gene itself (Prodigal's profile).
    #[pyo3(signature = (accession, kind="proteins", set=None, caller_gc=false))]
    fn gene_file(&self, py: Python<'_>, accession: &str, kind: &str, set: Option<&str>, caller_gc: bool) -> PyResult<String> {
        use gcompress_core::genes::Want;
        let want = match kind {
            "gff" => Want { gff: true, caller_gc, ..Want::NONE },
            "genes" => Want { fna: true, caller_gc, ..Want::NONE },
            "proteins" => Want { faa: true, caller_gc, ..Want::NONE },
            _ => return Err(PyValueError::new_err(format!("kind must be gff, genes or proteins, not {kind:?}"))),
        };
        self.id(accession)?;
        let f = work(py, || self.inner.gene_files(accession, set, want)).map_err(runtime)?;
        let text = match kind {
            "gff" => f.gff,
            "genes" => f.fna,
            _ => f.faa,
        };
        String::from_utf8(text).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Gene files of many genomes at once, as a dict from accession to text: `kind`, `set` and
    /// `caller_gc` as for `gene_file`. Each pack is decoded once, and the packs in parallel,
    /// where `gene_file` decodes a genome's pack on every call. Genomes without genes in the
    /// set are left out. Every file is held in memory until the call returns.
    #[pyo3(signature = (accessions, kind="proteins", set=None, caller_gc=false))]
    fn gene_files(&self, py: Python<'_>, accessions: Vec<String>, kind: &str, set: Option<&str>, caller_gc: bool) -> PyResult<HashMap<String, String>> {
        use gcompress_core::genes::Want;
        let want = match kind {
            "gff" => Want { gff: true, caller_gc, ..Want::NONE },
            "genes" => Want { fna: true, caller_gc, ..Want::NONE },
            "proteins" => Want { faa: true, caller_gc, ..Want::NONE },
            _ => return Err(PyValueError::new_err(format!("kind must be gff, genes or proteins, not {kind:?}"))),
        };
        let (ids, missing) = self.inner.resolve_accessions(accessions.iter().map(|s| s.as_str()));
        if let Some(m) = missing.first() {
            return Err(PyKeyError::new_err(format!("accession not in archive: {m}")));
        }
        let files = work(py, || self.inner.gene_files_of(&ids, set, want)).map_err(runtime)?;
        files
            .into_iter()
            .map(|(acc, f)| {
                let text = match kind {
                    "gff" => f.gff,
                    "genes" => f.fna,
                    _ => f.faa,
                };
                Ok((acc, String::from_utf8(text).map_err(|e| PyValueError::new_err(e.to_string()))?))
            })
            .collect()
    }

    /// GTDB taxonomy string of a genome.
    fn taxonomy(&self, accession: &str) -> PyResult<String> {
        let c = &self.inner.catalog;
        Ok(c.taxa[c.genomes[self.id(accession)? as usize].taxon as usize].clone())
    }

    /// The FASTA file of one genome as bytes, exactly as it was added.
    fn get<'py>(&self, py: Python<'py>, accession: &str) -> PyResult<Bound<'py, PyBytes>> {
        self.id(accession)?;
        let data = work(py, || self.inner.genome(accession)).map_err(runtime)?;
        Ok(PyBytes::new(py, &data))
    }

    /// Iterate over genomes as (accession, taxonomy, fasta bytes): those in `taxon`, those
    /// listed in `accessions`, both, or every genome when neither is given; then only those
    /// for which the SQL expression `where` is true. Genomes arrive in no particular order.
    /// With `verify`, each is checked against its MD5.
    #[pyo3(signature = (taxon=None, accessions=None, r#where=None, verify=false))]
    fn genomes(&self, py: Python<'_>, taxon: Option<&str>, accessions: Option<Vec<String>>, r#where: Option<&str>, verify: bool) -> PyResult<GenomeIter> {
        let c = &self.inner.catalog;
        let mut ids: Vec<u32> = Vec::new();
        if taxon.is_none() && accessions.is_none() {
            ids.extend(0..c.genomes.len() as u32);
        }
        if let Some(t) = taxon {
            ids.extend(c.genomes_in_taxon(t));
        }
        if let Some(list) = &accessions {
            let (found, missing) = self.inner.resolve_accessions(list.iter().map(|s| s.as_str()));
            if let Some(m) = missing.first() {
                return Err(PyKeyError::new_err(format!("accession not in archive: {m}")));
            }
            ids.extend(found);
        }
        ids.sort_unstable();
        ids.dedup();
        if let Some(w) = r#where {
            ids = self.ids_where(py, Some(ids), w)?;
        }
        let inner = self.inner.clone();
        let stream = work(py, move || inner.stream(ids, verify));
        Ok(GenomeIter { stream: Mutex::new(stream) })
    }

    /// The contigs of a genome as (name, length, description), without decoding sequence.
    fn contigs(&self, py: Python<'_>, accession: &str) -> PyResult<Vec<(String, u64, String)>> {
        let g = &self.inner.catalog.genomes[self.id(accession)? as usize];
        let index = work(py, || self.inner.read_pack_index(g.pack)).map_err(runtime)?;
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
        let seq = work(py, || self.inner.fetch_regions(&[region]).remove(0)).map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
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
        let seqs = work(py, || self.inner.fetch_regions(&rs));
        seqs.into_iter()
            .zip(&rs)
            .map(|(s, r)| {
                let s = s.map_err(|e| PyValueError::new_err(format!("{} {}: {e:#}", r.accession, r.contig)))?;
                String::from_utf8(s.seq).map_err(|_| PyValueError::new_err("the sequence is not text"))
            })
            .collect()
    }
}

/// Iterator returned by `Archive.genomes`.
#[pyclass(module = "gcompress")]
struct GenomeIter {
    stream: Mutex<GenomeStream>,
}

#[pymethods]
impl GenomeIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&self, py: Python<'py>) -> PyResult<Option<(String, String, Bound<'py, PyBytes>)>> {
        // waiting for the next genome must not hold the interpreter lock
        let item = work(py, || self.stream.lock().unwrap_or_else(|e| e.into_inner()).next());
        match item {
            None => Ok(None),
            Some(Err(e)) => Err(runtime(e)),
            Some(Ok(g)) => Ok(Some((g.accession, g.taxonomy, PyBytes::new(py, &g.fasta)))),
        }
    }
}

/// Number of decoding threads (0, the default: all cores). It applies from the next call; an
/// iterator from `genomes()` keeps the threads it started with. Returns True.
#[pyfunction]
fn set_threads(n: usize) -> bool {
    let mut p = POOL.lock().unwrap_or_else(|e| e.into_inner());
    if p.threads != n {
        p.threads = n;
        p.pool = None;
    }
    true
}

#[pymodule]
fn gcompress(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Archive>()?;
    m.add_class::<GenomeIter>()?;
    m.add_class::<Table>()?;
    m.add_function(wrap_pyfunction!(set_threads, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
