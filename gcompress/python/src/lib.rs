//! Python module `gcompress`: read-only access to gCompress archives.
//!
//! ```python
//! import gcompress
//! ar = gcompress.Archive("gtdb.gcz")
//! fasta = ar.get("GCF_000005845.2")                       # bytes
//! for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
//!     ...
//! ```
//!
//! Decoding runs on gCompress's thread pool with the interpreter lock released.

use gcompress_core::archive::{Archive as Core, GenomeStream, Region};
use pyo3::exceptions::{PyIOError, PyKeyError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

fn runtime(e: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
}

/// A gCompress archive, opened for reading.
#[pyclass(module = "gcompress")]
struct Archive {
    inner: Arc<Core>,
    path: String,
}

impl Archive {
    fn id(&self, accession: &str) -> PyResult<u32> {
        self.inner.catalog.lookup(&[accession])[0].ok_or_else(|| PyKeyError::new_err(format!("accession not in archive: {accession}")))
    }
}

#[pymethods]
impl Archive {
    /// Open `path`. `max_memory` (bytes) limits how many packs are decoded at once by their
    /// estimated memory; by default a pack is decoded on every thread.
    #[new]
    #[pyo3(signature = (path, max_memory=None))]
    fn new(path: &str, max_memory: Option<u64>) -> PyResult<Self> {
        let mut ar = Core::open(path.as_ref()).map_err(|e| PyIOError::new_err(format!("{e:#}")))?;
        ar.max_memory = max_memory.filter(|&m| m > 0);
        Ok(Archive { inner: Arc::new(ar), path: path.to_string() })
    }

    fn __len__(&self) -> usize {
        self.inner.catalog.genomes.len()
    }

    fn __contains__(&self, accession: &str) -> bool {
        self.inner.catalog.lookup(&[accession])[0].is_some()
    }

    fn __repr__(&self) -> String {
        format!("gcompress.Archive({:?}, {} genomes)", self.path, self.inner.catalog.genomes.len())
    }

    /// Key/value pairs recorded with `build --meta` or `append --meta`.
    #[getter]
    fn metadata(&self) -> HashMap<String, String> {
        self.inner.catalog.meta.iter().cloned().collect()
    }

    /// Accessions of all genomes, or of those in `taxon` (e.g. "g__Escherichia").
    #[pyo3(signature = (taxon=None))]
    fn accessions(&self, taxon: Option<&str>) -> Vec<String> {
        let c = &self.inner.catalog;
        match taxon {
            Some(t) => c.genomes_in_taxon(t).into_iter().map(|id| c.genomes[id as usize].accession.clone()).collect(),
            None => c.genomes.iter().map(|g| g.accession.clone()).collect(),
        }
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

    /// GTDB taxonomy string of a genome.
    fn taxonomy(&self, accession: &str) -> PyResult<String> {
        let c = &self.inner.catalog;
        Ok(c.taxa[c.genomes[self.id(accession)? as usize].taxon as usize].clone())
    }

    /// The FASTA file of one genome as bytes, exactly as it was added.
    fn get<'py>(&self, py: Python<'py>, accession: &str) -> PyResult<Bound<'py, PyBytes>> {
        self.id(accession)?;
        let data = py.allow_threads(|| self.inner.genome(accession)).map_err(runtime)?;
        Ok(PyBytes::new(py, &data))
    }

    /// Iterate over genomes as (accession, taxonomy, fasta bytes): those in `taxon`, those
    /// listed in `accessions`, both, or every genome when neither is given. Genomes arrive in
    /// no particular order. With `verify`, each is checked against its MD5.
    #[pyo3(signature = (taxon=None, accessions=None, verify=false))]
    fn genomes(&self, taxon: Option<&str>, accessions: Option<Vec<String>>, verify: bool) -> PyResult<GenomeIter> {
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
        Ok(GenomeIter { stream: Mutex::new(self.inner.stream(ids, verify)) })
    }

    /// The contigs of a genome as (name, length, description), without decoding sequence.
    fn contigs(&self, py: Python<'_>, accession: &str) -> PyResult<Vec<(String, u64, String)>> {
        let g = &self.inner.catalog.genomes[self.id(accession)? as usize];
        let index = py.allow_threads(|| self.inner.read_pack_index(g.pack)).map_err(runtime)?;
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
        let seq = py.allow_threads(|| self.inner.fetch_regions(&[region]).remove(0)).map_err(|e| PyValueError::new_err(format!("{e:#}")))?;
        String::from_utf8(seq.seq).map_err(|_| PyValueError::new_err("the sequence is not text"))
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
        let item = py.allow_threads(|| self.stream.lock().unwrap_or_else(|e| e.into_inner()).next());
        match item {
            None => Ok(None),
            Some(Err(e)) => Err(runtime(e)),
            Some(Ok(g)) => Ok(Some((g.accession, g.taxonomy, PyBytes::new(py, &g.fasta)))),
        }
    }
}

/// Number of decoding threads (default: all cores). Call it before the first read; it has
/// no effect once the thread pool exists.
#[pyfunction]
fn set_threads(n: usize) -> bool {
    rayon::ThreadPoolBuilder::new().num_threads(n).build_global().is_ok()
}

#[pymodule]
fn gcompress(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Archive>()?;
    m.add_class::<GenomeIter>()?;
    m.add_function(wrap_pyfunction!(set_threads, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
