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
use std::sync::atomic::{AtomicBool, Ordering};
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
            // the archive's lookup trims spaces; SQL equality does not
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

/// A word (a name or keyword), a string literal, or an operator of an SQL query.
#[derive(Debug, PartialEq)]
enum Token {
    Word(String),
    /// A name in quotes, which is never a keyword.
    Name(String),
    Text(String),
    Op(String),
}

/// The tokens of `sql`, without comments. Text SQLite would not take gives tokens all the same:
/// SQLite reports the error.
fn tokens(sql: &str) -> Vec<Token> {
    let mut out = Vec::new();
    let mut it = sql.chars().peekable();
    while let Some(c) = it.next() {
        match c {
            c if c.is_whitespace() => {}
            '\'' | '"' | '`' | '[' => {
                let close = if c == '[' { ']' } else { c };
                let mut s = String::new();
                while let Some(d) = it.next() {
                    if d != close {
                        s.push(d);
                    } else if c != '[' && it.peek() == Some(&close) {
                        s.push(d);
                        it.next();
                    } else {
                        break;
                    }
                }
                out.push(if c == '\'' { Token::Text(s) } else { Token::Name(s) });
            }
            '-' if it.peek() == Some(&'-') => while it.next().is_some_and(|d| d != '\n') {},
            '/' if it.peek() == Some(&'*') => {
                it.next();
                let mut last = ' ';
                for d in it.by_ref() {
                    if last == '*' && d == '/' {
                        break;
                    }
                    last = d;
                }
            }
            c if c.is_alphanumeric() || c == '_' => {
                let mut s = String::from(c);
                while let Some(d) = it.next_if(|d| d.is_alphanumeric() || *d == '_') {
                    s.push(d);
                }
                out.push(Token::Word(s));
            }
            '=' | '<' | '>' | '!' => {
                let mut s = String::from(c);
                while let Some(d) = it.next_if(|d| matches!(d, '=' | '>' | '<')) {
                    s.push(d);
                }
                out.push(Token::Op(s));
            }
            c => out.push(Token::Op(c.into())),
        }
    }
    out
}

/// The first comparison in `sql` of one of the columns `is` accepts with text that is not a
/// number: the column and the text. Seen are `column = 'text'` with any comparison, either way
/// round, `column IN ('text', …)` and `CASE column WHEN 'text'`.
fn compared_with_text(sql: &str, is: &dyn Fn(&str) -> bool) -> Option<(String, String)> {
    let t = tokens(sql);
    let key = |i: usize, words: &[&str]| matches!(t.get(i), Some(Token::Word(w)) if words.iter().any(|k| w.eq_ignore_ascii_case(k)));
    let op = |i: usize, ops: &[&str]| matches!(t.get(i), Some(Token::Op(o)) if ops.contains(&o.as_str()));
    let text = |i: usize| match t.get(i) {
        Some(Token::Text(s)) if s.trim().parse::<f64>().is_err() => Some(s.clone()),
        _ => None,
    };
    const COMPARE: [&str; 8] = ["=", "==", "!=", "<>", "<", ">", "<=", ">="];
    const LIKE: [&str; 3] = ["like", "glob", "is"];
    let name = |i: usize| match t.get(i) {
        Some(Token::Word(w) | Token::Name(w)) => Some(w.as_str()),
        _ => None,
    };
    // a name the query gives to something of its own is not the column
    let renamed = |n: &str| (1..t.len()).any(|i| key(i - 1, &["as"]) && name(i).is_some_and(|w| w.eq_ignore_ascii_case(n)));
    for i in 0..t.len() {
        let Some(n) = name(i).filter(|n| is(n)) else { continue };
        let mut found = None;
        // after the column: [NOT] operator, or IS [NOT]
        let mut j = i + 1;
        j += key(j, &["not"]) as usize;
        if op(j, &COMPARE) || key(j, &LIKE) {
            found = text(j + 1 + key(j + 1, &["not"]) as usize);
        } else if key(j, &["in"]) && op(j + 1, &["("]) {
            found = (j + 2..t.len()).take_while(|&k| !op(k, &[")", "("]) && !key(k, &["select", "values", "with"])).find_map(text);
        } else if key(j, &["when"]) {
            found = text(j + 1);
        }
        // before it, and before the table's name
        let mut b = i;
        while b >= 2 && op(b - 1, &["."]) {
            b -= 2;
        }
        if found.is_none() && b >= 2 && op(b - 1, &COMPARE) {
            found = text(b - 2);
        }
        if let Some(s) = found.filter(|_| !renamed(n)) {
            return Some((n.to_string(), s));
        }
    }
    None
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
                        ViewColumn::Catalog(crate::table::CatColumn::Accession | crate::table::CatColumn::Md5 | crate::table::CatColumn::Taxonomy | crate::table::CatColumn::Rank(_) | crate::table::CatColumn::Level(_)) => "TEXT",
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
                // SQLite's text of a real is its own: every row is read, and SQLite compares
                rusqlite::types::Value::Real(_) => return Ok(()),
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
/// a comma or a dot, not the `*` of `count(*)`, of a product or of a text.
fn selects_all(sql: &str) -> bool {
    tokens(sql).windows(2).any(|t| {
        matches!(&t[1], Token::Op(o) if o == "*")
            && match &t[0] {
                Token::Word(w) => ["select", "distinct", "all"].iter().any(|k| w.eq_ignore_ascii_case(k)),
                Token::Op(o) => o == "," || o == ".",
                _ => false,
            }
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
    cancel: Arc<AtomicBool>,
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
        // (the pragma can only lower the limit, for good, so one small budget would bind every
        // later connection of the process)
        // SAFETY: the call takes a number and touches SQLite's own state only, under its lock
        #[allow(unsafe_code)]
        unsafe {
            ffi::sqlite3_hard_heap_limit64(memory.map_or(0, |m| i64::try_from(m).unwrap_or(i64::MAX)))
        };
        // "name" is a column and nothing else: by default SQLite reads a misspelt "column" as text,
        // and the comparison is then true (or false) for every genome
        conn.set_db_config(rusqlite::config::DbConfig::SQLITE_DBCONFIG_DQS_DML, false)?;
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
        let cancel: Arc<AtomicBool> = Arc::default();
        let stop = Arc::clone(&cancel);
        conn.progress_handler(100_000, Some(move || stop.load(Ordering::Relaxed) || at.lock().unwrap_or_else(|e| e.into_inner()).is_some_and(|d| Instant::now() >= d)))?;
        Ok(Sql { conn, view, memory, timeout: None, deadline, cancel })
    }

    /// Stop each query that runs longer than `t` (none: no limit, the default).
    pub fn set_timeout(&mut self, t: Option<Duration>) {
        self.timeout = t;
    }

    /// A flag that stops the query running, and any later one, once it is true.
    pub fn cancel_flag(&self) -> Arc<AtomicBool> {
        Arc::clone(&self.cancel)
    }

    /// Decode, in parallel, the table columns a query names, before SQLite reads them one row
    /// at a time. Any word or quoted name of the query that names a column counts, so this may
    /// decode a column the query does not use, never miss one it does.
    fn preload(&self, sql: &str) -> Result<()> {
        let words: std::collections::HashSet<String> = tokens(sql).into_iter().filter_map(|t| if let Token::Word(w) | Token::Name(w) = t { Some(w.to_lowercase()) } else { None }).collect();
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
            // SQLite adds a hint after a name in double quotes: they are for names, not text
            // the name as it is, up to its last quote: one may have quotes inside
            let in_quotes = rest.strip_prefix('"').and_then(|r| r.split(" - should this be").next().unwrap_or(r).rsplit_once('"')).map(|(n, _)| n.to_string());
            let quoted = in_quotes.is_some();
            let name = in_quotes.unwrap_or_else(|| rest.split_whitespace().next().unwrap_or(rest).to_string());
            let name = name.as_str();
            let near = self.view.closest(name.rsplit('.').next().unwrap_or(name));
            let quotes = if quoted { "; text goes in single quotes, e.g. 'Denmark'" } else { "" };
            let hint = if near.is_empty() { String::new() } else { format!("; did you mean {}?", near.join(", ")) };
            return anyhow!("no such column: {name}{hint}{quotes} (`gcompress table schema ARCHIVE genomes` lists the columns)\n  in: {sql}");
        }
        if msg.contains("not authorized") {
            return anyhow!("{msg}: queries may only read (SELECT)");
        }
        if self.cancel.load(Ordering::Relaxed) {
            return anyhow!("the query was stopped\n  in: {sql}");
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

    /// Refuse a boolean column compared with text (review B60). It is 1 and 0 in SQL, so
    /// `representative = 't'`, as the table's file spells it, would be false for every genome.
    fn check_booleans(&self, sql: &str) -> Result<()> {
        // the types of every column of a name, in `genomes` and in the tables
        let types = |name: &str| -> Vec<crate::table::ColType> {
            let view = self.view.columns.iter().filter(|(n, _)| n.eq_ignore_ascii_case(name)).map(|(_, c)| match c {
                ViewColumn::Table(t, i) => self.view.tables[*t].column_type(*i),
                // `list` writes it as yes and no
                ViewColumn::Catalog(crate::table::CatColumn::Verbatim | crate::table::CatColumn::Representative) => crate::table::ColType::Boolean(4),
                ViewColumn::Catalog(_) => crate::table::ColType::Text,
            });
            let own = self.view.tables.iter().flat_map(|t| (0..t.n_columns()).filter(|&i| t.column_name(i).eq_ignore_ascii_case(name)).map(|i| t.column_type(i)));
            view.chain(own).collect()
        };
        let boolean = |name: &str| {
            let t = types(name);
            !t.is_empty() && t.iter().all(|t| t.spellings().is_some())
        };
        if let Some((name, text)) = compared_with_text(sql, &boolean) {
            let (t, f) = types(&name)[0].spellings().unwrap_or(("t", "f"));
            bail!("{name} is a boolean, which in SQL is 1 (written {t}) or 0 (written {f}), never text such as '{text}'; write {name} = 1 or {name} = 0\n  in: {sql}");
        }
        Ok(())
    }

    fn run(&self, sql: &str, mut header: impl FnMut(&[String]) -> Result<()>, mut row: impl FnMut(&rusqlite::Row) -> Result<()>) -> Result<()> {
        self.check_booleans(sql)?;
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
        // a table's column named `rowid` hides SQLite's; one of the other two names is then free
        let rowid = ["rowid", "_rowid_", "oid"].into_iter().find(|n| self.view.find(n).is_none()).ok_or_else(|| anyhow!("tables have columns named rowid, _rowid_ and oid: rename one to use --where"))?;
        let sql = format!("SELECT {rowid} FROM {} WHERE ({expr})", crate::table::GENOMES);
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
    use super::{compared_with_text, selects_all};

    /// Third review, B60.
    #[test]
    fn booleans_compared_with_text_are_found() {
        let is = |n: &str| n.eq_ignore_ascii_case("rep");
        for q in ["rep = 't'", "g.rep=='t'", "REP != 'f'", "\"rep\" <> 'true'", "'t' = rep", "'t' = g.\"rep\"", "rep IS NOT 't'", "rep NOT IN (1, 't')", "rep like 't%'", "rep NOT LIKE 't'", "CASE rep WHEN 't' THEN 1 END", "bases > 5 AND rep /* x */ = 't'", "rep = ''"] {
            assert!(compared_with_text(q, &is).is_some(), "{q}");
        }
        for q in ["rep", "rep = 1", "rep = '1'", "NOT rep AND x = 't'", "x = 't' AND rep", "x = 'rep = ''t'''", "rep IN (SELECT 't')", "x IN ('t') AND rep", "SELECT CASE WHEN rep THEN 't' ELSE 'f' END", "WITH a AS (SELECT y AS rep FROM t) SELECT rep = 't' FROM a", "rep = 1 -- rep = 't'", "'t' = x.y", "rep IS NULL"] {
            assert_eq!(compared_with_text(q, &is), None, "{q}");
        }
    }

    #[test]
    fn star_means_every_column_only_where_it_does() {
        for q in ["SELECT * FROM genomes", "select distinct * from t", "SELECT accession, * FROM genomes", "SELECT g.* FROM genomes g", "SELECT ALL *  FROM t", "SELECT 'a', * FROM t", "SELECT /* all */ * FROM t", "SELECT \"t\".* FROM t", "SELECT -- all\n * FROM t"] {
            assert!(selects_all(q), "{q}");
        }
        for q in ["SELECT count(*) FROM genomes", "SELECT bases * 2 FROM genomes", "SELECT accession FROM genomes", "SELECT recall*2 FROM t", "SELECT overall * 2 FROM t", "SELECT 1 FROM t WHERE c = 'x, *'", "SELECT 1 FROM t WHERE c = 'it''s, *' AND d = 2", "SELECT \"a, *\" FROM t", "SELECT [a, *], `b, *` FROM t", "SELECT 1 -- , *\n FROM t", "SELECT 1 /* , * */ FROM t", "SELECT 'é, *"] {
            assert!(!selects_all(q), "{q}");
        }
    }
}

/// For a query that found nothing: a name written with its rank prefix (`s__Helicobacter
/// pylori`) where the columns of ranks hold names without it, with what to write instead.
pub fn prefix_hint(sql: &str, names: &crate::table::ViewNames) -> Option<String> {
    let tokens = tokens(sql);
    let word = |w: &str| tokens.iter().any(|t| matches!(t, Token::Word(x) | Token::Name(x) if x.eq_ignore_ascii_case(w)));
    // the column `taxonomy` does have the prefixes
    if word("taxonomy") {
        return None;
    }
    let mut texts = tokens.iter().filter_map(|t| if let Token::Text(s) = t { Some(s.as_str()) } else { None });
    let (name, column) = match &names.ranks {
        // a rank the archive names, and any name written with a prefix
        Some(ranks) => {
            let column = ranks.iter().find(|r| word(r))?;
            (texts.find(|t| crate::table::bare_name(t).len() < t.len())?, column.as_str())
        }
        None => texts.find_map(|t| crate::table::PREFIX_RANKS.iter().find(|(c, p)| t.strip_prefix(*p).is_some_and(|r| r.starts_with("__")) && word(c)).map(|r| (t, r.0)))?,
    };
    let bare = crate::table::bare_name(name);
    Some(format!("the column {column} holds names without their rank prefix: '{bare}', not '{name}' (--taxon takes the prefix)"))
}

/// For a query that found nothing: a name it uses that is both a column of the catalogue, which
/// the query read, and of a table, whose column has another name in `genomes`.
pub fn shadow_hint(sql: &str, cat: &crate::catalog::Catalog) -> Option<String> {
    let renamed = crate::table::renamed_columns(&cat.tables, &cat.gene_sets, &crate::table::ViewNames::of(cat));
    if renamed.is_empty() {
        return None;
    }
    let tokens = tokens(sql);
    // ORDER, INDEX and GROUP without quotes are keywords, not columns
    let keyword = |w: &str| ["order", "index", "group"].iter().any(|k| w.eq_ignore_ascii_case(k));
    let column = |n: &str| tokens.iter().any(|t| matches!(t, Token::Name(x) if x.eq_ignore_ascii_case(n)) || matches!(t, Token::Word(x) if x.eq_ignore_ascii_case(n) && !keyword(x)));
    // a query that names the table has its columns under their own names
    let hits: Vec<_> = renamed.iter().filter(|r| r.by_catalog && column(&r.column) && !column(&r.table)).collect();
    let first = hits.first()?;
    let theirs: Vec<String> = hits.iter().filter(|r| r.column.eq_ignore_ascii_case(&first.column)).map(|r| format!("that of table {} is {}", r.table, r.shown)).collect();
    Some(format!("{} is the archive's own column here, and {}", first.column, theirs.join(", ")))
}

#[cfg(test)]
mod hint_tests {
    fn prefix_hint(q: &str) -> Option<String> {
        super::prefix_hint(q, &crate::table::ViewNames::default())
    }

    #[test]
    fn rank_prefixes_in_queries() {
        // an apostrophe in a comment or a quoted name does not start a text
        assert!(prefix_hint("SELECT accession -- the species' genomes\nFROM genomes WHERE species = 's__A a'").unwrap().contains("'A a'"));
        assert!(prefix_hint("SELECT \"3' end\" FROM genomes WHERE species = 's__A a'").unwrap().contains("'A a'"));
        assert!(prefix_hint("species = 's__Helicobacter pylori'").unwrap().contains("'Helicobacter pylori', not 's__Helicobacter pylori'"));
        assert!(prefix_hint("SELECT accession FROM genomes WHERE contigs > 1 AND Genus IN ('Vibrio', 'g__Escherichia')").unwrap().contains("column genus"));
        for q in ["species = 'Helicobacter pylori'", "taxonomy LIKE '%s__X'", "taxonomy LIKE 's__X' AND species = 's__X'", "note = 's__X'", "genus = 'it''s'", "genus = '", ""] {
            assert_eq!(prefix_hint(q), None, "{q}");
        }
    }
}
