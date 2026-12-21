//! SQL over an archive's catalogue and tables, run by SQLite (docs/METADATA.md §5).
//!
//! SQLite sees two kinds of virtual table, served from gCompress's own arrays without copying:
//! `genomes`, the [`GenomeView`] (one row per genome: the catalogue's columns and every
//! table's), and one table per stored table, by its name. Columns of stored tables are decoded
//! the first time a query uses them.
//!
//! The connection is in memory and locked down before any query runs: no extension loading,
//! no attached databases, defensive mode, and an authorizer that allows reading and nothing
//! else, so a query cannot write a file or change the connection.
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
use std::sync::Arc;

pub use rusqlite::types::ValueRef;

/// What a virtual table serves: the genome view, and either the genomes to show (`genomes`)
/// or a stored table (by its index).
struct Source {
    view: Arc<GenomeView>,
    ids: Option<Vec<u32>>,
}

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
        info.set_estimated_cost(rows as f64);
        info.set_estimated_rows(rows as i64);
        Ok(true)
    }

    fn open(&self) -> rusqlite::Result<Cursor> {
        Ok(Cursor { base: ffi::sqlite3_vtab_cursor::default(), src: self.src.clone(), table: self.table, pos: 0 })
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
    fn filter(&mut self, _idx_num: c_int, _idx_str: Option<&CStr>, _args: &Filters<'_>) -> rusqlite::Result<()> {
        self.pos = 0;
        Ok(())
    }
    fn next(&mut self) -> rusqlite::Result<()> {
        self.pos += 1;
        Ok(())
    }
    fn eof(&self) -> bool {
        self.pos >= self.len()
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

/// A locked-down SQLite connection over an archive's genome view.
pub struct Sql {
    conn: Connection,
    view: Arc<GenomeView>,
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
        let src = Arc::new(Source { view: view.clone(), ids });
        conn.create_module(c"gcz", &MODULE, Some(src))?;
        conn.execute_batch(&format!("CREATE VIRTUAL TABLE {} USING gcz", crate::table::GENOMES))?;
        for (i, t) in view.tables.iter().enumerate() {
            conn.execute_batch(&format!("CREATE VIRTUAL TABLE {} USING gcz({i})", quote(&t.entry.name)))?;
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
        Ok(Sql { conn, view })
    }

    /// Decode, in parallel, the table columns a query names, before SQLite reads them one row
    /// at a time. Any word of the query that names a column counts, so this may decode a column
    /// the query does not use, never miss one it does.
    fn preload(&self, sql: &str) -> Result<()> {
        let words: std::collections::HashSet<String> = sql.split(|c: char| !(c.is_alphanumeric() || c == '_')).filter(|w| !w.is_empty()).map(str::to_lowercase).collect();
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
        anyhow!("{msg}\n  in: {sql}")
    }

    /// Run `sql`, one query; `f` gets the column names once, then every row.
    pub fn query(&self, sql: &str, mut header: impl FnMut(&[String]) -> Result<()>, mut row: impl FnMut(&rusqlite::Row) -> Result<()>) -> Result<()> {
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
