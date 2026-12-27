//! A pack: a group of related genomes stored as separately compressed streams.
//!
//! Pack layout (all integers LEB128 unless noted):
//! ```text
//! magic "GCZP" | u8 version | n_genomes | u8 n_streams
//! per stream: u8 codec | raw_len | comp_len
//! stream payloads, concatenated in stream order
//! ```
//! Streams: DIR (per-genome layout), HDR (headers, '\n'-terminated), LEN (record lengths),
//! SEQ (residues, newlines removed), RAW (verbatim files that are not structured FASTA).

use crate::fasta::{self, Layout, StructuredLayout};
use crate::varint::{Reader, Writer};
use anyhow::{bail, Context, Result};
use md5::{Digest, Md5};
use crate::gseq::Reference;

pub const PACK_MAGIC: &[u8; 4] = b"GCZP";
pub const PACK_VERSION: u8 = 1;

pub const S_DIR: usize = 0;
pub const S_HDR: usize = 1;
pub const S_LEN: usize = 2;
pub const S_SEQ: usize = 3;
pub const S_RAW: usize = 4;
pub const N_STREAMS: usize = 5;
pub const STREAM_NAMES: [&str; N_STREAMS] = ["dir", "hdr", "len", "seq", "raw"];

pub const CODEC_STORE: u8 = 0;
pub const CODEC_ZSTD: u8 = 1;
pub const CODEC_GSEQ: u8 = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqCodec {
    Zstd,
    Gseq,
}

#[derive(Clone, Debug)]
pub struct CodecOptions {
    /// zstd level for the sequence stream.
    pub seq_level: i32,
    /// zstd level for the metadata streams (dir, hdr, len, raw).
    pub meta_level: i32,
    /// Upper bound on the zstd window (log2 bytes); the window is also capped by stream size.
    pub max_window_log: u32,
    /// Use zstd long-distance matching on the sequence and raw streams.
    pub long_distance: bool,
    /// Codec for the sequence stream.
    pub seq_codec: SeqCodec,
    /// Parameters of the gseq matcher.
    pub gseq: crate::gseq::MatchParams,
    /// gseq anchor mode: if > 0, genomes after the first `anchors` of a pack reference only the
    /// anchors and themselves, so one genome decodes without the rest of the pack (R4).
    pub anchors: usize,
    /// gseq in pieces: if > 0, genomes are cut into pieces of about this many residues, which the
    /// threads of the pool compress side by side, and which several can decode (`anchors` is then
    /// not used). [`crate::gseq::PIECE`] is a size that suits.
    pub pieces: u64,
}

impl Default for CodecOptions {
    fn default() -> Self {
        CodecOptions {
            seq_level: 15,
            meta_level: 19,
            max_window_log: 30,
            long_distance: true,
            seq_codec: SeqCodec::Gseq,
            gseq: crate::gseq::MatchParams::default(),
            anchors: 0,
            pieces: 0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GenomeMeta {
    pub raw_size: u64,
    pub md5: [u8; 16],
    pub n_records: u32,
    pub seq_len: u64,
    pub raw_mode: bool,
    /// Stored verbatim because of its CRLF line ends.
    pub crlf: bool,
}

#[derive(Clone, Debug, Default)]
pub struct StreamInfo {
    pub codec: u8,
    pub raw_len: u64,
    pub comp_len: u64,
}

pub fn md5_of(data: &[u8]) -> [u8; 16] {
    Md5::digest(data).into()
}

fn window_log_for(len: usize, max: u32) -> u32 {
    let need = (usize::BITS - len.saturating_sub(1).leading_zeros()).max(10);
    need.min(max).min(31)
}

fn compress_stream(data: &[u8], level: i32, long: bool, max_wlog: u32) -> Result<(u8, Vec<u8>)> {
    if data.is_empty() {
        return Ok((CODEC_STORE, Vec::new()));
    }
    use zstd::zstd_safe::CParameter;
    let mut c = zstd::bulk::Compressor::new(level)?;
    let wlog = window_log_for(data.len(), max_wlog);
    c.set_parameter(CParameter::WindowLog(wlog))?;
    if long {
        c.set_parameter(CParameter::EnableLongDistanceMatching(true))?;
    }
    c.set_parameter(CParameter::ChecksumFlag(true))?;
    let out = c.compress(data)?;
    if out.len() >= data.len() {
        Ok((CODEC_STORE, data.to_vec()))
    } else {
        Ok((CODEC_ZSTD, out))
    }
}

fn decompress_stream(info: &StreamInfo, data: &[u8], reference: Reference) -> Result<Vec<u8>> {
    match info.codec {
        CODEC_STORE => Ok(data.to_vec()),
        CODEC_GSEQ => crate::gseq::decode_ref(data, info.raw_len as usize, reference),
        CODEC_ZSTD => {
            let out = unzstd(data, info.raw_len)?;
            if out.len() as u64 != info.raw_len {
                bail!("stream length mismatch");
            }
            Ok(out)
        }
        c => bail!("unknown codec {c}"),
    }
}

/// Decompress one zstd frame of at most `max_len` bytes. The size comes from the frame, not
/// from a length field beside it, and a size that cannot be allocated is an error instead of
/// an abort.
pub(crate) fn unzstd(data: &[u8], max_len: u64) -> Result<Vec<u8>> {
    use zstd::zstd_safe::DParameter;
    let n = match zstd::zstd_safe::get_frame_content_size(data) {
        Ok(Some(n)) => n,
        _ => bail!("zstd frame does not state its size"),
    };
    if n > max_len {
        bail!("zstd frame of {n} bytes where at most {max_len} are expected");
    }
    let mut out = Vec::new();
    out.try_reserve_exact(n as usize).map_err(|_| anyhow::anyhow!("cannot allocate {n} bytes for a stream"))?;
    let mut d = zstd::bulk::Decompressor::new()?;
    d.set_parameter(DParameter::WindowLogMax(31))?;
    d.decompress_to_buffer(data, &mut out)?;
    Ok(out)
}

/// Sum of record lengths as a size, or an error if it overflows.
fn total_len(lens: &[u64]) -> Result<usize> {
    let mut sum = 0u64;
    for &l in lens {
        sum = sum.checked_add(l).context("record lengths overflow")?;
    }
    usize::try_from(sum).context("record lengths overflow")
}

/// The payload of each stream, in stream order.
fn stream_payloads<'a>(bytes: &'a [u8], h: &PackHeader) -> Result<Vec<&'a [u8]>> {
    let mut rest = bytes.get(h.header_len..).context("truncated pack")?;
    let mut out = Vec::with_capacity(h.streams.len());
    for s in &h.streams {
        if s.comp_len > rest.len() as u64 {
            bail!("truncated pack");
        }
        let (payload, tail) = rest.split_at(s.comp_len as usize);
        out.push(payload);
        rest = tail;
    }
    Ok(out)
}

/// Encode a list of genome files (raw bytes, already decompressed) into a pack.
pub fn encode_pack(genomes: &[Vec<u8>], opts: &CodecOptions) -> Result<(Vec<u8>, Vec<GenomeMeta>, Vec<StreamInfo>)> {
    let total: usize = genomes.iter().map(|g| g.len()).sum();
    encode_pack_from(genomes.iter().map(|g| Ok(g.clone())), genomes.len(), total, opts)
}

/// Encode genomes produced one at a time by `source` (each is dropped once parsed, so peak
/// memory is about one copy of the pack's residues). `size_hint` is the expected total bytes.
pub fn encode_pack_from<I>(source: I, n_genomes: usize, size_hint: usize, opts: &CodecOptions) -> Result<(Vec<u8>, Vec<GenomeMeta>, Vec<StreamInfo>)>
where
    I: IntoIterator<Item = Result<Vec<u8>>>,
{
    encode_pack_from_ref(source, n_genomes, size_hint, opts, Vec::new())
}

/// [`encode_pack_from`] with a reference: the sequence symbols of another pack (see
/// [`pack_symbols`]) that the gseq codec may match against. Decoding then needs the same
/// reference. Ignored by the zstd codec.
pub fn encode_pack_from_ref<I>(source: I, n_genomes: usize, size_hint: usize, opts: &CodecOptions, reference: Vec<u8>) -> Result<(Vec<u8>, Vec<GenomeMeta>, Vec<StreamInfo>)>
where
    I: IntoIterator<Item = Result<Vec<u8>>>,
{
    let mut all = Gathered { seq: Vec::with_capacity(size_hint), ..Default::default() };
    for g in source {
        all.add(&g?);
    }
    all.encode(n_genomes, opts, reference)
}

/// [`encode_pack_from_ref`] with the genomes read by the threads of the current pool: `read` gives
/// genome `i` of `n_genomes`. With [`CodecOptions::pieces`] these threads then compress them too.
pub fn encode_pack_parallel(read: impl Fn(usize) -> Result<Vec<u8>> + Sync, n_genomes: usize, size_hint: usize, opts: &CodecOptions, reference: Vec<u8>) -> Result<(Vec<u8>, Vec<GenomeMeta>, Vec<StreamInfo>)> {
    // as many at a time as keep the threads busy, but not many large ones
    const AT_ONCE_BASES: usize = 128 << 20;
    let at_once = (AT_ONCE_BASES / (size_hint / n_genomes.max(1)).max(1)).clamp(1, 4 * crate::share::MOST);
    let mut all = Gathered { seq: Vec::with_capacity(size_hint), ..Default::default() };
    for from in (0..n_genomes).step_by(at_once) {
        let some = crate::share::map(at_once.min(n_genomes - from), |i| -> Result<Gathered> {
            let mut one = Gathered::default();
            one.add(&read(from + i)?);
            Ok(one)
        });
        for one in some {
            all.append(one?);
        }
    }
    all.encode(n_genomes, opts, reference)
}

/// The streams of a pack before they are compressed, and what is known of its genomes.
#[derive(Default)]
struct Gathered {
    dir: Writer,
    hdr: Vec<u8>,
    len: Writer,
    seq: Vec<u8>,
    raw: Vec<u8>,
    metas: Vec<GenomeMeta>,
}

impl Gathered {
    /// Add a genome's file.
    fn add(&mut self, g: &[u8]) {
        let md5 = md5_of(g);
        let p = fasta::parse_checked(g);
        match &p.layout {
            Layout::Structured(l) => {
                let dir = &mut self.dir;
                dir.u8(0);
                dir.uvar(l.n_records as u64);
                dir.uvar(l.width as u64);
                dir.u8(l.final_newline as u8);
                dir.uvar(l.exceptions.len() as u64);
                let mut prev = 0u32;
                for &(ri, w) in &l.exceptions {
                    dir.uvar((ri - prev) as u64);
                    dir.uvar(w as u64);
                    prev = ri;
                }
                for h in &p.headers {
                    self.hdr.extend_from_slice(h);
                    self.hdr.push(b'\n');
                }
                for &sl in &p.seq_lens {
                    self.len.uvar(sl);
                }
                self.metas.push(GenomeMeta {
                    raw_size: g.len() as u64,
                    md5,
                    n_records: l.n_records,
                    seq_len: p.seq.len() as u64,
                    raw_mode: false,
                    crlf: false,
                });
                self.add_seq(p.seq);
            }
            Layout::Raw => {
                self.dir.u8(1);
                self.dir.uvar(g.len() as u64);
                self.raw.extend_from_slice(g);
                self.metas.push(GenomeMeta { raw_size: g.len() as u64, md5, n_records: 0, seq_len: 0, raw_mode: true, crlf: g.starts_with(b">") && memchr::memchr(b'\n', g).is_some_and(|i| g[..i].ends_with(b"\r")) });
            }
        }
    }

    fn add_seq(&mut self, more: Vec<u8>) {
        let seq = &mut self.seq;
        if seq.capacity() == 0 {
            *seq = more;
            return;
        }
        // grow by at most 1/8 at a time: a doubling Vec could hold 2x the pack
        if seq.len() + more.len() > seq.capacity() {
            seq.reserve_exact((seq.len() + more.len() - seq.capacity()).max(seq.capacity() / 8));
        }
        seq.extend_from_slice(&more);
    }

    /// Add the genomes of `o` after those here: nothing in the streams depends on what is before it.
    fn append(&mut self, o: Gathered) {
        self.dir.fixed(&o.dir.buf);
        self.hdr.extend_from_slice(&o.hdr);
        self.len.fixed(&o.len.buf);
        self.raw.extend_from_slice(&o.raw);
        self.metas.extend(o.metas);
        self.add_seq(o.seq);
    }

    /// Compress the streams and put the pack together.
    fn encode(self, n_genomes: usize, opts: &CodecOptions, reference: Vec<u8>) -> Result<(Vec<u8>, Vec<GenomeMeta>, Vec<StreamInfo>)> {
        let Gathered { dir, hdr, len, seq, raw, metas } = self;
        if metas.len() != n_genomes {
            bail!("pack source produced {} genomes, expected {}", metas.len(), n_genomes);
        }
        let seq_len = seq.len() as u64;
        let code_seq = |seq: Vec<u8>, reference| -> Result<(u8, Vec<u8>)> {
            if opts.seq_codec != SeqCodec::Gseq || seq.is_empty() {
                return compress_stream(&seq, opts.seq_level, opts.long_distance, opts.max_window_log);
            }
            let genome_res: Vec<u64> = metas.iter().map(|m| m.seq_len).collect();
            let coded = match opts.pieces {
                0 => crate::gseq::encode_owned_ref(seq, &opts.gseq, &genome_res, opts.anchors, reference),
                n => crate::gseq::encode_pieces(seq, &opts.gseq, &genome_res, n, reference),
            };
            Ok((CODEC_GSEQ, coded?.0))
        };
        // in stream order, but for the sequence
        let others: [(&[u8], bool); 4] = [(&dir.buf, false), (&hdr, false), (&len.buf, false), (&raw, opts.long_distance)];
        let code_others = || others.iter().map(|&(data, long)| Ok((compress_stream(data, opts.meta_level, long, opts.max_window_log)?, data.len() as u64))).collect::<Result<Vec<_>>>();
        let (seq_out, streams) = if opts.pieces > 0 {
            // side by side: the headers of a species pack take one thread seconds
            let (input, coded, streams) = (std::sync::Mutex::new(Some((seq, reference))), std::sync::OnceLock::new(), std::sync::OnceLock::new());
            crate::share::out(2, |i| {
                if i == 0 {
                    let (seq, reference) = input.lock().unwrap_or_else(|e| e.into_inner()).take().unwrap_or_default();
                    let _ = coded.set(code_seq(seq, reference));
                } else {
                    let _ = streams.set(code_others());
                }
            });
            (coded.into_inner().context("the sequence was not encoded")?, streams.into_inner().context("the headers were not encoded")?)
        } else {
            (code_seq(seq, reference), code_others())
        };
        let mut streams = streams?;
        streams.insert(S_SEQ, (seq_out?, seq_len));
        let mut out = Writer::new();
        out.fixed(PACK_MAGIC);
        out.u8(PACK_VERSION);
        out.uvar(n_genomes as u64);
        out.u8(N_STREAMS as u8);
        let mut infos = Vec::with_capacity(N_STREAMS);
        for ((codec, comp), raw_len) in &streams {
            out.u8(*codec);
            out.uvar(*raw_len);
            out.uvar(comp.len() as u64);
            infos.push(StreamInfo { codec: *codec, raw_len: *raw_len, comp_len: comp.len() as u64 });
        }
        for ((_, comp), _) in streams {
            out.fixed(&comp);
        }
        Ok((out.buf, metas, infos))
    }
}

pub struct PackHeader {
    pub n_genomes: usize,
    pub streams: Vec<StreamInfo>,
    pub header_len: usize,
}

pub fn read_pack_header(bytes: &[u8]) -> Result<PackHeader> {
    let mut r = Reader::new(bytes);
    if r.fixed(4)? != PACK_MAGIC {
        bail!("bad pack magic");
    }
    let v = r.u8()?;
    if v != PACK_VERSION {
        bail!("unsupported pack version {v}");
    }
    let n_genomes = usize::try_from(r.uvar()?).context("bad genome count")?;
    let ns = r.u8()? as usize;
    if ns != N_STREAMS {
        bail!("unexpected stream count {ns}");
    }
    let mut streams = Vec::with_capacity(ns);
    for _ in 0..ns {
        streams.push(StreamInfo { codec: r.u8()?, raw_len: r.uvar()?, comp_len: r.uvar()? });
    }
    Ok(PackHeader { n_genomes, streams, header_len: r.pos() })
}

enum Kind {
    Structured(StructuredLayout),
    Raw(usize),
}

struct DirEntry {
    kind: Kind,
    hdr_start: usize,
    rec_start: usize,
    seq_start: usize,
    raw_start: usize,
}

pub struct DecodedPack {
    dir: Vec<DirEntry>,
    hdr: Vec<u8>,
    hdr_ranges: Vec<(usize, usize)>,
    lens: Vec<u64>,
    seq: Vec<u8>,
    raw: Vec<u8>,
    /// Genomes whose sequence was decoded (None = all).
    valid: Option<Vec<bool>>,
}

pub fn decode_pack(bytes: &[u8]) -> Result<DecodedPack> {
    decode_pack_subset(bytes, None)
}

/// Decode a pack. With `want = Some(ids)`, sequence data is decoded only as far as needed for
/// those genomes (a gseq stream built in anchor mode then decodes only the anchors plus the
/// wanted genomes); other genomes of the returned pack cannot be rendered.
pub fn decode_pack_subset(bytes: &[u8], want: Option<&[usize]>) -> Result<DecodedPack> {
    decode_pack_ref(bytes, want, Reference::default())
}

/// The 2-bit sequence symbols of a pack (all residues, non-ACGT runs removed), for use as
/// the reference of another pack. `reference` is this pack's own reference, if it has one.
pub fn pack_symbols<'r>(bytes: &[u8], reference: impl Into<Reference<'r>>) -> Result<Vec<u8>> {
    let reference = reference.into();
    let h = read_pack_header(bytes)?;
    let (s, data) = (&h.streams[S_SEQ], stream_payloads(bytes, &h)?[S_SEQ]);
    if s.codec == CODEC_GSEQ {
        crate::gseq::GseqStream::open(data, s.raw_len as usize)?.decode_symbols(reference)
    } else {
        Ok(crate::gseq::symbols_of(decompress_stream(s, data, reference)?))
    }
}

/// Parse a pack's directory against its header and length streams: one entry per genome,
/// the byte range of every header line, and every record length. `seq_total` and `raw_total`
/// are the decoded lengths of the sequence and verbatim streams, which the directory must
/// account for exactly.
#[allow(clippy::type_complexity)]
fn parse_index(n_genomes: usize, dir_buf: &[u8], hdr: &[u8], len_buf: &[u8], seq_total: u64, raw_total: usize) -> Result<(Vec<DirEntry>, Vec<(usize, usize)>, Vec<u64>)> {
    let mut hdr_ranges = Vec::new();
    let mut s = 0usize;
    for e in memchr::memchr_iter(b'\n', hdr) {
        hdr_ranges.push((s, e));
        s = e + 1;
    }
    let mut lens = Vec::new();
    let mut lr = Reader::new(len_buf);
    while !lr.is_empty() {
        lens.push(lr.uvar()?);
    }

    // every genome takes at least two bytes of the directory
    if n_genomes > dir_buf.len() / 2 {
        bail!("pack directory too short for {} genomes", n_genomes);
    }
    let mut dir = Vec::with_capacity(n_genomes);
    let mut r = Reader::new(dir_buf);
    let (mut hdr_pos, mut rec_pos, mut seq_pos, mut raw_pos) = (0usize, 0usize, 0usize, 0usize);
    for _ in 0..n_genomes {
        match r.u8()? {
            0 => {
                let n_records = r.u32()?;
                let width = r.u32()?;
                let final_newline = r.u8()? != 0;
                let ne = r.count(2)?;
                let mut exceptions = Vec::with_capacity(ne);
                let mut prev = 0u32;
                for _ in 0..ne {
                    let step = r.u32()?;
                    // each record has one width at most
                    prev = prev.checked_add(step).filter(|&p| (step > 0 || exceptions.is_empty()) && (p as u64) < n_records as u64).context("pack directory: bad line-width exception")?;
                    exceptions.push((prev, r.u32()?));
                }
                let nr = n_records as usize;
                if nr > lens.len() - rec_pos || nr > hdr_ranges.len() - hdr_pos {
                    bail!("pack directory inconsistent with streams");
                }
                let sl = total_len(&lens[rec_pos..rec_pos + nr])?;
                dir.push(DirEntry {
                    kind: Kind::Structured(StructuredLayout { n_records, width, exceptions, final_newline }),
                    hdr_start: hdr_pos,
                    rec_start: rec_pos,
                    seq_start: seq_pos,
                    raw_start: raw_pos,
                });
                hdr_pos += nr;
                rec_pos += nr;
                seq_pos = seq_pos.checked_add(sl).context("pack directory: sequence lengths overflow")?;
            }
            1 => {
                let n = usize::try_from(r.uvar()?).ok().filter(|&n| n <= raw_total - raw_pos).context("pack directory: verbatim file beyond its stream")?;
                dir.push(DirEntry { kind: Kind::Raw(n), hdr_start: hdr_pos, rec_start: rec_pos, seq_start: seq_pos, raw_start: raw_pos });
                raw_pos += n;
            }
            m => bail!("unknown genome mode {m}"),
        }
    }
    // the directory must account for every stream exactly, before anything is sliced by it
    if seq_pos as u64 != seq_total || raw_pos != raw_total || rec_pos != lens.len() || hdr_pos != hdr_ranges.len() {
        bail!("pack directory does not match its streams");
    }
    Ok((dir, hdr_ranges, lens))
}

/// A pack's directory, headers and record lengths without its sequence: enough to list the
/// contigs of its genomes and to find where a contig's residues are.
pub struct PackIndex {
    dir: Vec<DirEntry>,
    hdr: Vec<u8>,
    hdr_ranges: Vec<(usize, usize)>,
    lens: Vec<u64>,
}

/// One FASTA record of a genome.
#[derive(Clone, Copy, Debug)]
pub struct Contig<'a> {
    /// The header line without its `>`.
    pub header: &'a [u8],
    /// Residues in the record.
    pub len: u64,
    /// Position of its first residue in the pack's sequence stream.
    pub start: usize,
    /// Line width of the record in the original file.
    pub width: u32,
}

impl<'a> Contig<'a> {
    /// The sequence name: the header up to the first space or tab.
    pub fn name(&self) -> &'a [u8] {
        let end = self.header.iter().position(|&b| b == b' ' || b == b'\t').unwrap_or(self.header.len());
        &self.header[..end]
    }

    /// The header after the name and the whitespace that follows it.
    pub fn description(&self) -> &'a [u8] {
        let rest = &self.header[self.name().len()..];
        let skip = rest.iter().position(|&b| b != b' ' && b != b'\t').unwrap_or(rest.len());
        &rest[skip..]
    }
}

/// How many bytes from the start of a pack [`read_pack_index`] needs: the pack header and the
/// directory, header and length streams, which come before the sequence.
pub fn index_len(h: &PackHeader) -> Result<usize> {
    let mut n = h.header_len as u64;
    for s in &h.streams[..S_SEQ] {
        n = n.checked_add(s.comp_len).context("bad stream length in pack header")?;
    }
    usize::try_from(n).context("bad stream length in pack header")
}

/// Read a pack's index from its first [`index_len`] bytes (the whole pack works too).
pub fn read_pack_index(bytes: &[u8]) -> Result<PackIndex> {
    let h = read_pack_header(bytes)?;
    let mut rest = bytes.get(h.header_len..).context("truncated pack")?;
    let mut data = Vec::with_capacity(S_SEQ);
    for s in &h.streams[..S_SEQ] {
        if s.comp_len > rest.len() as u64 {
            bail!("truncated pack");
        }
        let (payload, tail) = rest.split_at(s.comp_len as usize);
        data.push(decompress_stream(s, payload, Reference::default()).context("decompressing pack stream")?);
        rest = tail;
    }
    let len_buf = data.pop().unwrap();
    let hdr = data.pop().unwrap();
    let dir_buf = data.pop().unwrap();
    let raw_total = usize::try_from(h.streams[S_RAW].raw_len).context("bad stream length in pack header")?;
    let (dir, hdr_ranges, lens) = parse_index(h.n_genomes, &dir_buf, &hdr, &len_buf, h.streams[S_SEQ].raw_len, raw_total)?;
    Ok(PackIndex { dir, hdr, hdr_ranges, lens })
}

impl PackIndex {
    pub fn n_genomes(&self) -> usize {
        self.dir.len()
    }

    /// The records of genome `i` in file order, or `None` if the genome is stored verbatim
    /// (its file was not FASTA that could be taken apart).
    pub fn contigs(&self, i: usize) -> Result<Option<Vec<Contig<'_>>>> {
        let e = self.dir.get(i).context("genome index out of range")?;
        let Kind::Structured(l) = &e.kind else { return Ok(None) };
        let nr = l.n_records as usize;
        let mut exceptions = l.exceptions.iter().peekable();
        let mut start = e.seq_start;
        let mut out = Vec::with_capacity(nr);
        for j in 0..nr {
            let (a, b) = self.hdr_ranges[e.hdr_start + j];
            let len = self.lens[e.rec_start + j];
            let width = match exceptions.peek() {
                Some(&&(record, w)) if record as usize == j => {
                    exceptions.next();
                    w
                }
                _ => l.width,
            };
            out.push(Contig { header: &self.hdr[a..b], len, start, width });
            // record lengths were summed with overflow checks when the directory was parsed
            start += len as usize;
        }
        Ok(Some(out))
    }
}

/// Residues `[a, b)` of a pack's sequence stream for each of `ranges`, decoding as little of
/// the stream as its codec allows. `reference` as for [`decode_pack_ref`].
pub fn decode_residue_ranges<'r>(bytes: &[u8], reference: impl Into<Reference<'r>>, ranges: &[(usize, usize)]) -> Result<Vec<Vec<u8>>> {
    let h = read_pack_header(bytes)?;
    let (s, data) = (&h.streams[S_SEQ], stream_payloads(bytes, &h)?[S_SEQ]);
    if s.codec == CODEC_GSEQ {
        let n_res = usize::try_from(s.raw_len).context("bad stream length in pack header")?;
        return crate::gseq::GseqStream::open(data, n_res).context("decoding gseq stream")?.decode_ranges_ref(reference, ranges);
    }
    let seq = decompress_stream(s, data, Reference::default())?;
    ranges.iter().map(|&(a, b)| seq.get(a..b).map(|r| r.to_vec()).context("residue range out of bounds")).collect()
}

/// [`decode_pack_subset`] for a pack encoded with a reference. A reference that is not needed
/// afterwards is best handed over as a `Vec`: its memory is used for the pack, where a borrowed
/// one is copied.
pub fn decode_pack_ref<'r>(bytes: &[u8], want: Option<&[usize]>, reference: impl Into<Reference<'r>>) -> Result<DecodedPack> {
    // for the sequence stream, the only one that needs it
    let mut reference = Some(reference.into());
    let h = read_pack_header(bytes)?;
    let mut data = Vec::with_capacity(N_STREAMS);
    let mut seq_src: Option<(&StreamInfo, &[u8])> = None;
    for (si, (s, payload)) in h.streams.iter().zip(stream_payloads(bytes, &h)?).enumerate() {
        if si == S_SEQ && want.is_some() && s.codec == CODEC_GSEQ {
            seq_src = Some((s, payload));
            data.push(Vec::new());
        } else {
            let r = if si == S_SEQ { reference.take() } else { None }.unwrap_or_default();
            data.push(decompress_stream(s, payload, r).context("decompressing pack stream")?);
        }
    }
    let raw = data.pop().unwrap();
    let mut seq = data.pop().unwrap();
    let len_buf = data.pop().unwrap();
    let hdr = data.pop().unwrap();
    let dir_buf = data.pop().unwrap();

    let seq_total = seq_src.map_or(seq.len() as u64, |(info, _)| info.raw_len);
    let (dir, hdr_ranges, lens) = parse_index(h.n_genomes, &dir_buf, &hdr, &len_buf, seq_total, raw.len())?;
    let mut valid = None;
    if let Some((info, payload)) = seq_src {
        let want = want.unwrap();
        let reference = reference.take().unwrap_or_default();
        let n_res = info.raw_len as usize;
        let gs = crate::gseq::GseqStream::open(payload, n_res).context("decoding gseq stream")?;
        let mut ok = vec![false; dir.len()];
        let mut ranges = Vec::new();
        // residues wanted, and where the last of them ends: nothing after that is decoded
        let (mut wanted, mut end) = (0usize, 0usize);
        for &i in want {
            let e = dir.get(i).context("genome index out of range")?;
            if let (Kind::Structured(l), false) = (&e.kind, ok[i]) {
                let sl = total_len(&lens[e.rec_start..e.rec_start + l.n_records as usize])?;
                ranges.push((e.seq_start, e.seq_start + sl));
                wanted += sl;
                end = end.max(e.seq_start + sl);
            }
            ok[i] = true;
        }
        // Few genomes of the stretch up to `end`: take just their residues (in anchor mode
        // this also skips the blocks of the other genomes). Otherwise decode that stretch as
        // one piece and expand it in place, which needs no second copy of the residues.
        let sparse = wanted < end / 2 || (gs.anchored() && want.len() < dir.len() / 2);
        if sparse {
            seq = vec![0u8; end];
            for (r, v) in ranges.iter().zip(gs.decode_ranges_ref(reference, &ranges)?) {
                seq[r.0..r.1].copy_from_slice(&v);
            }
        } else {
            seq = gs.decode_prefix_ref(reference, end)?;
        }
        valid = Some(ok);
    }
    Ok(DecodedPack { dir, hdr, hdr_ranges, lens, seq, raw, valid })
}

impl DecodedPack {
    /// The pack's sequence symbols (as [`pack_symbols`]); only for a fully decoded pack.
    pub fn symbols(&self) -> Result<Vec<u8>> {
        self.check_whole()?;
        Ok(crate::gseq::symbols_of(self.seq.clone()))
    }

    /// [`Self::symbols`] of a pack that is not needed any more, in the memory of its sequence.
    pub fn into_symbols(self) -> Result<Vec<u8>> {
        self.check_whole()?;
        Ok(crate::gseq::symbols_of(self.seq))
    }

    fn check_whole(&self) -> Result<()> {
        if self.valid.is_some() {
            bail!("pack was only partially decoded");
        }
        Ok(())
    }

    pub fn n_genomes(&self) -> usize {
        self.dir.len()
    }

    /// Append genome `i` (index within the pack) as FASTA text to `out`.
    pub fn render_genome(&self, i: usize, out: &mut Vec<u8>) -> Result<()> {
        let e = self.dir.get(i).context("genome index out of range")?;
        if let Some(v) = &self.valid {
            if !v[i] {
                bail!("genome {i} was not decoded in this partial pack decode");
            }
        }
        match &e.kind {
            Kind::Raw(n) => {
                out.extend_from_slice(&self.raw[e.raw_start..e.raw_start + n]);
                Ok(())
            }
            Kind::Structured(l) => {
                let nr = l.n_records as usize;
                let lens = &self.lens[e.rec_start..e.rec_start + nr];
                let sl: u64 = lens.iter().sum();
                let seq = &self.seq[e.seq_start..e.seq_start + sl as usize];
                let hdrs = self.hdr_ranges[e.hdr_start..e.hdr_start + nr].iter().map(|&(a, b)| &self.hdr[a..b]);
                fasta::render(l, hdrs, lens, seq, out)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_roundtrip() {
        let genomes: Vec<Vec<u8>> = vec![
            b">c1 genome one\nACGTACGTAC\nGTAC\n>c2\nNNNNACGT\n".to_vec(),
            b"not fasta at all\r\n".to_vec(),
            b">x\nacgt\nac".to_vec(),
            b">c1 genome one\nACGTACGTAC\nGTAC\n>c2\nNNNNACGT\n".to_vec(),
            Vec::new(),
        ];
        let (bytes, metas, infos) = encode_pack(&genomes, &CodecOptions::default()).unwrap();
        assert_eq!(infos.len(), N_STREAMS);
        assert!(metas[1].raw_mode && metas[4].raw_mode && !metas[0].raw_mode);
        let d = decode_pack(&bytes).unwrap();
        assert_eq!(d.n_genomes(), genomes.len());
        for (i, g) in genomes.iter().enumerate() {
            let mut out = Vec::new();
            d.render_genome(i, &mut out).unwrap();
            assert_eq!(&out, g);
            assert_eq!(md5_of(&out), metas[i].md5);
        }
    }

    /// A record has at most one line width of its own: a second would hide those after it.
    #[test]
    fn line_width_exceptions_are_distinct() {
        // three records of one residue, each exception as (step from the one before, width)
        let parse = |exceptions: &[(u64, u64)]| {
            let mut dir = Writer::new();
            dir.u8(0);
            dir.uvar(3);
            dir.uvar(60);
            dir.u8(1);
            dir.uvar(exceptions.len() as u64);
            for &(step, width) in exceptions {
                dir.uvar(step);
                dir.uvar(width);
            }
            parse_index(1, &dir.buf, b"a\nb\nc\n", &[1, 1, 1], 3, 0).is_ok()
        };
        assert!(parse(&[]) && parse(&[(0, 70), (1, 80), (1, 90)]) && parse(&[(2, 70)]));
        assert!(!parse(&[(0, 70), (0, 80)]) && !parse(&[(1, 70), (0, 80), (1, 90)]) && !parse(&[(3, 70)]) && !parse(&[(2, 70), (1, 70)]));
    }

    /// Every subset of a pack decodes to the same genomes as a full decode, whichever of
    /// the partial paths it takes, and genomes that were not asked for are refused.
    #[test]
    fn any_subset_decodes() {
        let mut seed = 0x243f_6a88_85a3_08d3u64;
        let mut rng = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let base: Vec<u8> = (0..4000).map(|_| b"ACGT"[(rng() % 4) as usize]).collect();
        let mut genomes: Vec<Vec<u8>> = Vec::new();
        for i in 0..7usize {
            if i == 2 {
                genomes.push(b"not fasta\r\n".to_vec());
                continue;
            }
            let mut s = base.clone();
            for _ in 0..30 {
                let at = (rng() % 4000) as usize;
                s[at] = b"ACGTNacgt"[(rng() % 9) as usize];
            }
            // genomes of different sizes, so a few of them can be most of the residues
            s.truncate(500 + 500 * i);
            let mut g = format!(">contig{i} some text\n").into_bytes();
            for line in s.chunks(70) {
                g.extend_from_slice(line);
                g.push(b'\n');
            }
            genomes.push(g);
        }
        let reference = crate::gseq::symbols_of(base.clone());
        let source = || genomes.iter().map(|g| Ok(g.clone()));
        let total: usize = genomes.iter().map(|g| g.len()).sum();
        let anchored = CodecOptions { anchors: 2, ..Default::default() };
        let pieces = CodecOptions { pieces: 700, ..Default::default() };
        let packs = [
            (encode_pack_from(source(), genomes.len(), total, &CodecOptions::default()).unwrap().0, Vec::new()),
            (encode_pack_from(source(), genomes.len(), total, &anchored).unwrap().0, Vec::new()),
            (encode_pack_from(source(), genomes.len(), total, &pieces).unwrap().0, Vec::new()),
            (encode_pack_parallel(|i| Ok(genomes[i].clone()), genomes.len(), total, &pieces, reference.clone()).unwrap().0, reference.clone()),
            (encode_pack_from_ref(source(), genomes.len(), total, &CodecOptions::default(), reference.clone()).unwrap().0, reference.clone()),
        ];
        assert_eq!(packs[3].0, encode_pack_from_ref(source(), genomes.len(), total, &pieces, reference.clone()).unwrap().0);
        for (p, (bytes, reference)) in packs.iter().enumerate() {
            for mask in 0u32..1 << genomes.len() {
                let want: Vec<usize> = (0..genomes.len()).filter(|i| mask >> i & 1 == 1).collect();
                let d = decode_pack_ref(bytes, Some(&want), reference).unwrap();
                for (i, g) in genomes.iter().enumerate() {
                    let mut out = Vec::new();
                    match d.render_genome(i, &mut out) {
                        Ok(()) => assert!(want.contains(&i) && &out == g, "pack {p}, subset {mask:b}, genome {i}"),
                        Err(_) => assert!(!want.contains(&i), "pack {p}, subset {mask:b}, genome {i} missing"),
                    }
                }
            }
        }
    }

    #[test]
    fn window_log() {
        assert_eq!(window_log_for(0, 30), 10);
        assert_eq!(window_log_for(1 << 20, 30), 20);
        assert_eq!(window_log_for((1 << 20) + 1, 30), 21);
        assert_eq!(window_log_for(usize::MAX, 30), 30);
    }
}
