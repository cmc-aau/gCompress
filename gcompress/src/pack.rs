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

fn decompress_stream(info: &StreamInfo, data: &[u8], reference: &[u8]) -> Result<Vec<u8>> {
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
    let total = size_hint;
    let mut dir = Writer::new();
    let mut hdr: Vec<u8> = Vec::new();
    let mut len = Writer::new();
    let mut seq: Vec<u8> = Vec::with_capacity(total);
    let mut raw: Vec<u8> = Vec::new();
    let mut metas = Vec::with_capacity(n_genomes);

    for g in source {
        let g = g?;
        let g = &g;
        let md5 = md5_of(g);
        let p = fasta::parse_checked(g);
        match &p.layout {
            Layout::Structured(l) => {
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
                    hdr.extend_from_slice(h);
                    hdr.push(b'\n');
                }
                for &sl in &p.seq_lens {
                    len.uvar(sl);
                }
                // grow by at most 1/8 at a time: a doubling Vec could hold 2x the pack
                if seq.len() + p.seq.len() > seq.capacity() {
                    seq.reserve_exact((seq.len() + p.seq.len() - seq.capacity()).max(seq.capacity() / 8));
                }
                seq.extend_from_slice(&p.seq);
                metas.push(GenomeMeta {
                    raw_size: g.len() as u64,
                    md5,
                    n_records: l.n_records,
                    seq_len: p.seq.len() as u64,
                    raw_mode: false,
                });
            }
            Layout::Raw => {
                dir.u8(1);
                dir.uvar(g.len() as u64);
                raw.extend_from_slice(g);
                metas.push(GenomeMeta { raw_size: g.len() as u64, md5, n_records: 0, seq_len: 0, raw_mode: true });
            }
        }
    }

    if metas.len() != n_genomes {
        bail!("pack source produced {} genomes, expected {}", metas.len(), n_genomes);
    }
    let seq_len = seq.len() as u64;
    let seq_out = if opts.seq_codec == SeqCodec::Gseq && !seq.is_empty() {
        let genome_res: Vec<u64> = metas.iter().map(|m| m.seq_len).collect();
        (CODEC_GSEQ, crate::gseq::encode_owned_ref(seq, &opts.gseq, &genome_res, opts.anchors, reference)?.0)
    } else {
        let r = compress_stream(&seq, opts.seq_level, opts.long_distance, opts.max_window_log)?;
        drop(seq);
        r
    };
    let mut infos = Vec::with_capacity(N_STREAMS);
    let mut payloads = Vec::with_capacity(N_STREAMS);
    let others: [(usize, &[u8], i32, bool); 4] = [
        (S_DIR, &dir.buf, opts.meta_level, false),
        (S_HDR, &hdr, opts.meta_level, false),
        (S_LEN, &len.buf, opts.meta_level, false),
        (S_RAW, &raw, opts.meta_level, opts.long_distance),
    ];
    let mut seq_out = Some(seq_out);
    for si in 0..N_STREAMS {
        if si == S_SEQ {
            let (codec, comp) = seq_out.take().unwrap();
            infos.push(StreamInfo { codec, raw_len: seq_len, comp_len: comp.len() as u64 });
            payloads.push(comp);
            continue;
        }
        let &(_, data, level, long) = others.iter().find(|o| o.0 == si).unwrap();
        let (codec, comp) = compress_stream(data, level, long, opts.max_window_log)?;
        infos.push(StreamInfo { codec, raw_len: data.len() as u64, comp_len: comp.len() as u64 });
        payloads.push(comp);
    }
    let mut out = Writer::new();
    out.fixed(PACK_MAGIC);
    out.u8(PACK_VERSION);
    out.uvar(n_genomes as u64);
    out.u8(N_STREAMS as u8);
    for i in &infos {
        out.u8(i.codec);
        out.uvar(i.raw_len);
        out.uvar(i.comp_len);
    }
    for p in payloads {
        out.fixed(&p);
    }
    Ok((out.buf, metas, infos))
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
    decode_pack_ref(bytes, want, &[])
}

/// The 2-bit sequence symbols of a pack (all residues, non-ACGT runs removed), for use as
/// the reference of another pack. `reference` is this pack's own reference, if it has one.
pub fn pack_symbols(bytes: &[u8], reference: &[u8]) -> Result<Vec<u8>> {
    let h = read_pack_header(bytes)?;
    let (s, data) = (&h.streams[S_SEQ], stream_payloads(bytes, &h)?[S_SEQ]);
    if s.codec == CODEC_GSEQ {
        crate::gseq::GseqStream::open(data, s.raw_len as usize)?.decode_symbols(reference)
    } else {
        Ok(crate::gseq::symbols_of(decompress_stream(s, data, reference)?))
    }
}

/// [`decode_pack_subset`] for a pack encoded with a reference.
pub fn decode_pack_ref(bytes: &[u8], want: Option<&[usize]>, reference: &[u8]) -> Result<DecodedPack> {
    let h = read_pack_header(bytes)?;
    let mut data = Vec::with_capacity(N_STREAMS);
    let mut seq_src: Option<(&StreamInfo, &[u8])> = None;
    for (si, (s, payload)) in h.streams.iter().zip(stream_payloads(bytes, &h)?).enumerate() {
        if si == S_SEQ && want.is_some() && s.codec == CODEC_GSEQ {
            seq_src = Some((s, payload));
            data.push(Vec::new());
        } else {
            let r = if si == S_SEQ { reference } else { &[] };
            data.push(decompress_stream(s, payload, r).context("decompressing pack stream")?);
        }
    }
    let raw = data.pop().unwrap();
    let mut seq = data.pop().unwrap();
    let len_buf = data.pop().unwrap();
    let hdr = data.pop().unwrap();
    let dir_buf = data.pop().unwrap();

    let mut hdr_ranges = Vec::new();
    let mut s = 0usize;
    for e in memchr::memchr_iter(b'\n', &hdr) {
        hdr_ranges.push((s, e));
        s = e + 1;
    }
    let mut lens = Vec::new();
    let mut lr = Reader::new(&len_buf);
    while !lr.is_empty() {
        lens.push(lr.uvar()?);
    }

    // every genome takes at least two bytes of the directory
    if h.n_genomes > dir_buf.len() / 2 {
        bail!("pack directory too short for {} genomes", h.n_genomes);
    }
    let mut dir = Vec::with_capacity(h.n_genomes);
    let mut r = Reader::new(&dir_buf);
    let (mut hdr_pos, mut rec_pos, mut seq_pos, mut raw_pos) = (0usize, 0usize, 0usize, 0usize);
    for _ in 0..h.n_genomes {
        match r.u8()? {
            0 => {
                let n_records = r.u32()?;
                let width = r.u32()?;
                let final_newline = r.u8()? != 0;
                let ne = r.count(2)?;
                let mut exceptions = Vec::with_capacity(ne);
                let mut prev = 0u32;
                for _ in 0..ne {
                    prev = prev.checked_add(r.u32()?).context("pack directory: bad line-width exception")?;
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
                let n = usize::try_from(r.uvar()?).ok().filter(|&n| n <= raw.len() - raw_pos).context("pack directory: verbatim file beyond its stream")?;
                dir.push(DirEntry { kind: Kind::Raw(n), hdr_start: hdr_pos, rec_start: rec_pos, seq_start: seq_pos, raw_start: raw_pos });
                raw_pos += n;
            }
            m => bail!("unknown genome mode {m}"),
        }
    }
    // the directory must account for every stream exactly, before anything is sliced by it
    let seq_total = seq_src.map_or(seq.len() as u64, |(info, _)| info.raw_len);
    if seq_pos as u64 != seq_total || raw_pos != raw.len() || rec_pos != lens.len() || hdr_pos != hdr_ranges.len() {
        bail!("pack directory does not match its streams");
    }
    let mut valid = None;
    if let Some((info, payload)) = seq_src {
        let want = want.unwrap();
        let n_res = info.raw_len as usize;
        let gs = crate::gseq::GseqStream::open(payload, n_res).context("decoding gseq stream")?;
        let mut ok = vec![false; dir.len()];
        let mut ranges = Vec::new();
        for &i in want {
            let e = dir.get(i).context("genome index out of range")?;
            ok[i] = true;
            if let Kind::Structured(l) = &e.kind {
                let sl = total_len(&lens[e.rec_start..e.rec_start + l.n_records as usize])?;
                ranges.push((e.seq_start, e.seq_start + sl));
            }
        }
        seq = vec![0u8; n_res];
        for (r, v) in ranges.iter().zip(gs.decode_ranges_ref(reference, &ranges)?) {
            seq[r.0..r.1].copy_from_slice(&v);
        }
        valid = Some(ok);
    }
    Ok(DecodedPack { dir, hdr, hdr_ranges, lens, seq, raw, valid })
}

impl DecodedPack {
    /// The pack's sequence symbols (as [`pack_symbols`]); only for a fully decoded pack.
    pub fn symbols(&self) -> Result<Vec<u8>> {
        if self.valid.is_some() {
            bail!("pack was only partially decoded");
        }
        Ok(crate::gseq::symbols_of(self.seq.clone()))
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

    #[test]
    fn window_log() {
        assert_eq!(window_log_for(0, 30), 10);
        assert_eq!(window_log_for(1 << 20, 30), 20);
        assert_eq!(window_log_for((1 << 20) + 1, 30), 21);
        assert_eq!(window_log_for(usize::MAX, 30), 30);
    }
}
