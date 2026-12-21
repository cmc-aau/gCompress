//! SQL over an archive's catalogue and tables, run by SQLite (docs/METADATA.md §5).
//!
//! SQLite sees two kinds of virtual table, served from gCompress's own arrays without copying:
//! `genomes`, the [`GenomeView`] (one row per genome: the catalogue's columns and every
//! table's), and one table per stored table, by its name. Columns of stored tables are decoded
//! the first time a query uses them.
//!
//! The connection is in memory and locked down before any query runs: no extension loading,
//! no attached databases, defensive mode, and an authorizer that allows reading and nothing
//! else, so a query cannot write a file or change the connection. Its sorts and temporary
//! tables are held in memory too (SQLite would write them to /var/tmp), within the archive's
//! memory budget, and [`Sql::set_timeout`] limits how long a query may run (review U11).
//!
//! Implementing a virtual table means implementing rusqlite's `unsafe` traits; this module is
//! the third place in gCompress with `unsafe` (DESIGN §19.8). It holds no unsafe blocks of its
//! own: the traits are unsafe because SQLite calls them through raw pointers, which rusqlite
//! manages. Only the three `unsafe impl`s below are allowed `unsafe`.

use crate::table::{format_date, Cell, GenomeView, ViewColumn};
use anyhow::{anyhow, bail, Result};
use rusqlite::hooks::{AuthAction, AuthContext, Authorization};
use rusqlite::limits::Limit;
use rusqlite::vtab::{Context, CreateVTab, Filters, IndexInfo, Module, VTab, VTabConnection, VTabCursor, VTabKind};
use rusqlite::{ffi, Connection};
use std::borrow::Cow;
use std::ffi::{c_int, CStr, CString};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

pub use rusqlite::types::ValueRef;

/// What a virtual table serves: the genome view, and either the genomes to show (`genomes`)
/// or a stored table (by its index).
struct Source {
    view: Arc<GenomeView>,
    ids: Option<Vec<u32>>,
    /// Accession -> cursor position, built when first needed: for `genomes` with `ids`
    /// (slot 0), and for each stored table (slot 1 + its index). `genomes` without `ids` uses
    /// the archive's own index.
    index: Vec<std::sync::OnceLock<std::collections::HashMap<String, usize>>>,
}

impl Source {
    /// The cursor position of the row of accession `acc` in `genomes` (`table` `None`) or in
    /// stored table `table`, if there is one.
    fn position(&self, table: Option<usize>, acc: &str) -> Option<usize> {
        let ar = &self.view.archive;
        if let (None, None) = (table, &self.ids) {
            // the archive's lookup accepts RS_ and GB_; SQL equality does not
            return ar.lookup(&[acc])[0].filter(|&id| ar.catalog.genomes[id as usize].accession == acc).map(|id| id as usize);
        }
        let slot = table.map_or(0, |t| t + 1);
        let m = self.index[slot].get_or_init(|| match table {
            None => self.ids.iter().flatten().enumerate().map(|(pos, &id)| (ar.catalog.genomes[id as usize].accession.clone(), pos)).collect(),
            Some(t) => {
                let t = &self.view.tables[t];
                match t.column(0) {
                    Ok(keys) => t.live_rows().iter().enumerate().filter_map(|(pos, &row)| if let Cell::Text(a) = keys.cell(row as usize) { Some((a.to_string(), pos)) } else { None }).collect(),
                    Err(_) => Default::default(),
                }
            }
        });
        m.get(acc).copied()
    }
}

/// `idx_num` of a scan that reads the one row whose accession equals the filter's argument.
const BY_ACCESSION: c_int = 1;

fn set(ctx: &mut Context, c: Cell) -> rusqlite::Result<()> {
    match c {
        Cell::Null => ctx.set_result(rusqlite::types::Null),
        Cell::Int(v) => ctx.set_result(v),
        Cell::Real(v) => ctx.set_result(v),
        Cell::Bool(b) => ctx.set_result(i64::from(b)),
        Cell::Date(d) => ctx.set_result(format_date(d)),
        Cell::Text(s) => ctx.set_result(s),
        Cell::Owned(s) => ctx.set_result(&s),
    }
}

fn module_error(e: anyhow::Error) -> rusqlite::Error {
    rusqlite::Error::ModuleError(format!("{e:#}"))
}

fn quote(name: &str) -> String {
    format!("\"{}\"", name.replace('"', "\"\""))
}

/// Check that a `--where` expression stays inside the `WHERE (…)` it is put in: outside quoted
/// text its parentheses balance and never close more than they open, and it has no comment
/// and no `;`. Without this, `1) UNION SELECT …` would add rows from outside the filter.
fn check_expression(expr: &str) -> Result<()> {
    let mut depth = 0usize;
    let mut chars = expr.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\'' | '"' | '`' | '[' => {
                // quoted text or a quoted name; a doubled quote inside is the quote itself
                let close = if c == '[' { ']' } else { c };
                loop {
                    match chars.next() {
                        None => bail!("unclosed {c} in {expr:?}"),
                        Some(d) if d == close => {
                            if c != '[' && chars.peek() == Some(&close) {
                                chars.next();
                            } else {
                                break;
                            }
                        }
                        Some(_) => {}
                    }
                }
            }
            '(' => depth += 1,
            ')' => match depth.checked_sub(1) {
                Some(d) => depth = d,
                None => bail!("{expr:?} closes a parenthesis it did not open; give one expression, e.g. \"bases > 5000000 AND contigs < 50\""),
            },
            ';' => bail!("{expr:?} has a ';'; give one expression"),
            '-' if chars.peek() == Some(&'-') => bail!("{expr:?} has a comment (--)"),
            '/' if chars.peek() == Some(&'*') => bail!("{expr:?} has a comment (/*)"),
            _ => {}
        }
    }
    if depth > 0 {
        bail!("{expr:?} leaves a parenthesis open");
    }
    Ok(())
}

fn decl(ty: crate::table::ColType) -> &'static str {
    use crate::table::ColType::*;
    match ty {
        Integer | Boolean(_) => "INTEGER",
        Real => "REAL",
        Date | Text => "TEXT",
    }
}

/// The virtual table: `genomes` when `table` is `None`, else stored table `table`.
#[repr(C)]
struct Tab {
    base: ffi::sqlite3_vtab,
    src: Arc<Source>,
    table: Option<usize>,
}

// SQLite's part of the struct is raw pointers; the connection that owns them is used on one
// thread at a time
#[allow(unsafe_code)]
unsafe impl Send for Tab {}

#[allow(unsafe_code)]
unsafe impl VTab for Tab {
    type Aux = Arc<Source>;
    type Cursor<'a> = Cursor;

    fn connect(_db: &mut VTabConnection, aux: Option<&Arc<Source>>, _module: &str, _db_name: &str, _table: &str, args: &[&str]) -> rusqlite::Result<(Cow<'static, CStr>, Self)> {
        let src = aux.ok_or_else(|| rusqlite::Error::ModuleError("no source".into()))?.clone();
        // the module's argument: the index of a stored table
        let table = match args.first() {
            Some(a) => Some(a.trim().parse::<usize>().ok().filter(|&i| i < src.view.tables.len()).ok_or_else(|| rusqlite::Error::ModuleError("bad table".into()))?),
            None => None,
        };
        let cols: Vec<String> = match table {
            None => src
                .view
                .columns
                .iter()
                .map(|(n, c)| {
                    let ty = match c {
                        ViewColumn::Catalog(crate::table::CatColumn::Accession | crate::table::CatColumn::Md5 | crate::table::CatColumn::Taxonomy | crate::table::CatColumn::Rank(_)) => "TEXT",
                        ViewColumn::Catalog(_) => "INTEGER",
                        ViewColumn::Table(t, i) => decl(src.view.tables[*t].column_type(*i)),
                    };
                    format!("{} {ty}", quote(n))
                })
                .collect(),
            Some(t) => {
                let t = &src.view.tables[t];
                (0..t.n_columns()).map(|i| format!("{} {}", quote(t.column_name(i)), decl(t.column_type(i)))).collect()
            }
        };
        let schema = CString::new(format!("CREATE TABLE x({})", cols.join(", "))).map_err(|_| rusqlite::Error::ModuleError("a column name holds a NUL".into()))?;
        Ok((Cow::Owned(schema), Tab { base: ffi::sqlite3_vtab::default(), src, table }))
    }

    fn best_index(&self, info: &mut IndexInfo) -> rusqlite::Result<bool> {
        let rows = match self.table {
            Some(t) => self.src.view.tables[t].live_rows().len(),
            None => self.src.ids.as_ref().map_or(self.src.view.archive.catalog.genomes.len(), |v| v.len()),
        };
        // `accession = x` (review E10): one row found by its accession, where a join would
        // otherwise scan the whole table for each row of the other. Only under the default
        // collation, and SQLite still checks the row it gets.
        let key = match self.table {
            Some(_) => Some(0),
            None => self.src.view.columns.iter().position(|(_, c)| matches!(c, ViewColumn::Catalog(crate::table::CatColumn::Accession))),
        };
        let eq = info.constraints().enumerate().find(|(i, c)| c.is_usable() && Some(c.column() as usize) == key && c.operator() == rusqlite::vtab::IndexConstraintOp::SQLITE_INDEX_CONSTRAINT_EQ && info.collation(*i).is_ok_and(|n| n.eq_ignore_ascii_case("BINARY"))).map(|(i, _)| i);
        if let Some(i) = eq {
            info.constraint_usage(i).set_argv_index(1);
            info.set_idx_num(BY_ACCESSION);
            info.set_estimated_cost(1.0);
            info.set_estimated_rows(1);
            return Ok(true);
        }
        info.set_estimated_cost(rows as f64);
        info.set_estimated_rows(rows as i64);
        Ok(true)
    }

    fn open(&self) -> rusqlite::Result<Cursor> {
        Ok(Cursor { base: ffi::sqlite3_vtab_cursor::default(), src: self.src.clone(), table: self.table, pos: 0, end: usize::MAX })
    }
}

impl CreateVTab for Tab {
    const KIND: VTabKind = VTabKind::Default;
}

#[repr(C)]
struct Cursor {
    base: ffi::sqlite3_vtab_cursor,
    src: Arc<Source>,
    table: Option<usize>,
    pos: usize,
    /// The scan stops here (or at the table's end): one row past the row found by accession.
    end: usize,
}

impl Cursor {
    fn len(&self) -> usize {
        match self.table {
            Some(t) => self.src.view.tables[t].live_rows().len(),
            None => self.src.ids.as_ref().map_or(self.src.view.archive.catalog.genomes.len(), |v| v.len()),
        }
    }
    /// The genome id (or the table row) at the cursor. A stored table shows only the rows of
    /// genomes in the catalogue.
    fn id(&self) -> u32 {
        match (&self.src.ids, self.table) {
            (_, Some(t)) => self.src.view.tables[t].live_rows()[self.pos],
            (Some(ids), None) => ids[self.pos],
            (None, None) => self.pos as u32,
        }
    }
}

#[allow(unsafe_code)]
unsafe impl VTabCursor for Cursor {
    fn filter(&mut self, idx_num: c_int, _idx_str: Option<&CStr>, args: &Filters<'_>) -> rusqlite::Result<()> {
        self.pos = 0;
        self.end = usize::MAX;
        if idx_num == BY_ACCESSION {
            // the column is TEXT: a number compares as its text, NULL matches nothing
            let acc = match args.get::<rusqlite::types::Value>(0)? {
                rusqlite::types::Value::Text(t) => Some(t),
                rusqlite::types::Value::Integer(i) => Some(i.to_string()),
                _ => None,
            };
            match acc.and_then(|a| self.src.position(self.table, &a)) {
                Some(p) => (self.pos, self.end) = (p, p + 1),
                None => self.end = 0,
            }
        }
        Ok(())
    }
    fn next(&mut self) -> rusqlite::Result<()> {
        self.pos += 1;
        Ok(())
    }
    fn eof(&self) -> bool {
        self.pos >= self.len().min(self.end)
    }
    fn column(&self, ctx: &mut Context, i: c_int) -> rusqlite::Result<()> {
        let view = &self.src.view;
        let cell = match self.table {
            None => view.cell(self.id(), view.columns[i as usize].1),
            Some(t) => view.tables[t].column(i as usize).map(|c| c.cell(self.id() as usize)),
        };
        set(ctx, cell.map_err(module_error)?)
    }
    /// In `genomes`, the genome's id in the catalogue; in a stored table, the row.
    fn rowid(&self) -> rusqlite::Result<i64> {
        Ok(i64::from(self.id()))
    }
}

/// Whether `sql` selects every column (`SELECT *`, `t.*`): a `*` after SELECT, DISTINCT, ALL,
/// a comma or a dot, not the `*` of `count(*)` or of a product.
fn selects_all(sql: &str) -> bool {
    let lower = sql.to_lowercase();
    lower.match_indices('*').any(|(i, _)| {
        let before = lower[..i].trim_end();
        before.ends_with(',') || before.ends_with('.') || ["select", "distinct", "all"].iter().any(|w| before.ends_with(w) && !before[..before.len() - w.len()].ends_with(|c: char| c.is_alphanumeric() || c == '_'))
    })
}

/// A locked-down SQLite connection over an archive's genome view.
pub struct Sql {
    conn: Connection,
    view: Arc<GenomeView>,
    /// SQLite's heap limit: the archive's memory budget.
    memory: Option<u64>,
    timeout: Option<Duration>,
    /// When the query running must stop, checked by SQLite's progress handler.
    deadline: Arc<Mutex<Option<Instant>>>,
}

/// The value of a result column, as text for output.
pub fn write_value(v: rusqlite::types::ValueRef, out: &mut String) {
    use rusqlite::types::ValueRef::*;
    use std::fmt::Write;
    match v {
        Null => {}
        Integer(i) => {
            let _ = write!(out, "{i}");
        }
        Real(r) => crate::table::write_real(r, out),
        Text(t) => out.push_str(&String::from_utf8_lossy(t)),
        Blob(b) => b.iter().for_each(|x| {
            let _ = write!(out, "{x:02x}");
        }),
    }
}

impl Sql {
    /// A connection whose `genomes` holds the genomes `ids` (all when `None`), in that order.
    pub fn open(view: Arc<GenomeView>, ids: Option<Vec<u32>>) -> Result<Sql> {
        let conn = Connection::open_in_memory()?;
        const MODULE: Module<Tab> = Module::read_only_module();
        let index = (0..=view.tables.len()).map(|_| Default::default()).collect();
        let src = Arc::new(Source { view: view.clone(), ids, index });
        conn.create_module(c"gcz", &MODULE, Some(src))?;
        conn.execute_batch(&format!("CREATE VIRTUAL TABLE {} USING gcz", crate::table::GENOMES))?;
        for (i, t) in view.tables.iter().enumerate() {
            conn.execute_batch(&format!("CREATE VIRTUAL TABLE {} USING gcz({i})", quote(&t.entry.name)))?;
        }
        // sorts and temporary tables in memory, not files, within the memory budget. The heap
        // limit is SQLite's, for the whole process; the archive's data is not counted in it
        conn.pragma_update(None, "temp_store", "MEMORY")?;
        let memory = view.archive.max_memory;
        if let Some(m) = memory {
            conn.query_row(&format!("PRAGMA hard_heap_limit = {m}"), [], |_| Ok(()))?;
        }
        // lock down: nothing a query does may reach a file or change the connection
        conn.set_limit(Limit::SQLITE_LIMIT_ATTACHED, 0)?;
        conn.set_db_config(rusqlite::config::DbConfig::SQLITE_DBCONFIG_DEFENSIVE, true)?;
        conn.set_db_config(rusqlite::config::DbConfig::SQLITE_DBCONFIG_TRUSTED_SCHEMA, false)?;
        let mut conn = conn;
        conn.authorizer(Some(|ctx: AuthContext<'_>| match ctx.action {
            AuthAction::Select | AuthAction::Read { .. } | AuthAction::Function { .. } | AuthAction::Recursive => Authorization::Allow,
            _ => Authorization::Deny,
        }))?;
        let deadline: Arc<Mutex<Option<Instant>>> = Arc::default();
        let at = Arc::clone(&deadline);
        conn.progress_handler(100_000, Some(move || at.lock().unwrap_or_else(|e| e.into_inner()).is_some_and(|d| Instant::now() >= d)))?;
        Ok(Sql { conn, view, memory, timeout: None, deadline })
    }

    /// Stop each query that runs longer than `t` (none: no limit, the default).
    pub fn set_timeout(&mut self, t: Option<Duration>) {
        self.timeout = t;
    }

    /// Decode, in parallel, the table columns a query names, before SQLite reads them one row
    /// at a time. Any word of the query that names a column counts, so this may decode a column
    /// the query does not use, never miss one it does.
    fn preload(&self, sql: &str) -> Result<()> {
        let words: std::collections::HashSet<String> = sql.split(|c: char| !(c.is_alphanumeric() || c == '_')).filter(|w| !w.is_empty()).map(str::to_lowercase).collect();
        if selects_all(sql) {
            let all: Vec<ViewColumn> = self.view.columns.iter().map(|c| c.1).collect();
            return self.view.preload(&all);
        }
        let mut cols: Vec<ViewColumn> = self.view.columns.iter().filter(|(n, _)| words.contains(&n.to_lowercase())).map(|c| c.1).collect();
        // a stored table's own columns, when the query names the table
        for (ti, t) in self.view.tables.iter().enumerate() {
            if words.contains(&t.entry.name) {
                cols.extend((1..t.n_columns()).filter(|&i| words.contains(&t.column_name(i).to_lowercase())).map(|i| ViewColumn::Table(ti, i)));
            }
        }
        self.view.preload(&cols)
    }

    fn explain(&self, e: rusqlite::Error, sql: &str) -> anyhow::Error {
        let msg = e.to_string();
        if let Some(rest) = msg.strip_prefix("no such column: ") {
            let name = rest.split_whitespace().next().unwrap_or(rest);
            let near = self.view.closest(name.rsplit('.').next().unwrap_or(name));
            let hint = if near.is_empty() { String::new() } else { format!("; did you mean {}?", near.join(", ")) };
            return anyhow!("no such column: {name}{hint} (`gcompress table schema ARCHIVE genomes` lists the columns)\n  in: {sql}");
        }
        if msg.contains("not authorized") {
            return anyhow!("{msg}: queries may only read (SELECT)");
        }
        if let (rusqlite::Error::SqliteFailure(f, _), Some(t)) = (&e, self.timeout) {
            if f.code == rusqlite::ErrorCode::OperationInterrupted {
                return anyhow!("the query was stopped after its time limit of {} s (--timeout)\n  in: {sql}", t.as_secs_f64());
            }
        }
        if let (rusqlite::Error::SqliteFailure(f, _), Some(m)) = (&e, self.memory) {
            if f.code == rusqlite::ErrorCode::OutOfMemory {
                let budget = if m >= 1 << 30 { format!("{:.1} GB", m as f64 / (1u64 << 30) as f64) } else { format!("{} MB", m >> 20) };
                return anyhow!("the query needs more memory than the budget of {budget} allows (--max-memory; 0 for no limit)\n  in: {sql}");
            }
        }
        anyhow!("{msg}\n  in: {sql}")
    }

    /// Run `sql`, one query; `f` gets the column names once, then every row.
    pub fn query(&self, sql: &str, header: impl FnMut(&[String]) -> Result<()>, row: impl FnMut(&rusqlite::Row) -> Result<()>) -> Result<()> {
        // the time limit counts from here, decoding the columns included
        *self.deadline.lock().unwrap_or_else(|e| e.into_inner()) = self.timeout.map(|t| Instant::now() + t);
        let r = self.run(sql, header, row);
        *self.deadline.lock().unwrap_or_else(|e| e.into_inner()) = None;
        r
    }

    fn run(&self, sql: &str, mut header: impl FnMut(&[String]) -> Result<()>, mut row: impl FnMut(&rusqlite::Row) -> Result<()>) -> Result<()> {
        self.preload(sql)?;
        let mut st = self.conn.prepare(sql).map_err(|e| self.explain(e, sql))?;
        if !st.readonly() {
            bail!("queries may only read (SELECT)");
        }
        let names: Vec<String> = st.column_names().map(|s| s.to_string()).collect();
        header(&names)?;
        let mut rows = st.query([]).map_err(|e| self.explain(e, sql))?;
        while let Some(r) = rows.next().map_err(|e| self.explain(e, sql))? {
            row(r)?;
        }
        Ok(())
    }

    /// The genomes of `genomes` (those the connection was opened with) for which `expr` is true.
    pub fn ids_where(&self, expr: &str) -> Result<Vec<u32>> {
        check_expression(expr)?;
        let sql = format!("SELECT rowid FROM {} WHERE ({expr})", crate::table::GENOMES);
        let n = self.view.archive.catalog.genomes.len();
        let mut ids = Vec::new();
        self.query(
            &sql,
            |_| Ok(()),
            |r| {
                let id = r.get::<_, i64>(0)?;
                match u32::try_from(id) {
                    Ok(i) if (i as usize) < n => ids.push(i),
                    _ => bail!("row {id} is not a genome of the archive"),
                }
                Ok(())
            },
        )?;
        Ok(ids)
    }

    /// The first column of every row of `sql`, as text (accessions, for `--sql`).
    pub fn first_column(&self, sql: &str) -> Result<Vec<String>> {
        let mut out = Vec::new();
        let mut s = String::new();
        self.query(
            sql,
            |names| {
                if names.is_empty() {
                    bail!("the query returns no columns")
                } else {
                    Ok(())
                }
            },
            |r| {
                s.clear();
                write_value(r.get_ref(0)?, &mut s);
                out.push(s.clone());
                Ok(())
            },
        )?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::selects_all;

    #[test]
    fn star_means_every_column_only_where_it_does() {
        for q in ["SELECT * FROM genomes", "select distinct * from t", "SELECT accession, * FROM genomes", "SELECT g.* FROM genomes g", "SELECT ALL *  FROM t"] {
            assert!(selects_all(q), "{q}");
        }
        for q in ["SELECT count(*) FROM genomes", "SELECT bases * 2 FROM genomes", "SELECT accession FROM genomes", "SELECT recall*2 FROM t", "SELECT overall * 2 FROM t"] {
            assert!(!selects_all(q), "{q}");
        }
    }
}
