//! Just enough of the tar format to write a stream of regular files (`extract --tar`).
//!
//! A member is a 512-byte ustar header, the file's bytes, and zero padding to the next 512-byte
//! boundary. The stream ends with two zero blocks, padded to a multiple of [`RECORD`] bytes.

use anyhow::{bail, Result};

pub const BLOCK: usize = 512;
/// Tar writers pad the whole stream to a multiple of this (blocking factor 20).
pub const RECORD: u64 = 10_240;

/// Largest size the 11-digit octal field holds; larger sizes use the GNU base-256 form.
const MAX_OCTAL_SIZE: u64 = 0o77_777_777_777;

/// Header for a regular file `name` of `size` bytes, mode 0644, owned by root.
pub fn header(name: &str, size: u64, mtime: u64) -> Result<[u8; BLOCK]> {
    if name.is_empty() || name.len() > 100 {
        bail!("{name:?} cannot be a tar member name (1 to 100 bytes)");
    }
    let mut h = [0u8; BLOCK];
    h[..name.len()].copy_from_slice(name.as_bytes());
    octal(&mut h[100..108], 0o644);
    octal(&mut h[108..116], 0); // uid
    octal(&mut h[116..124], 0); // gid
    if size <= MAX_OCTAL_SIZE {
        octal(&mut h[124..136], size);
    } else {
        h[124] = 0x80;
        h[128..136].copy_from_slice(&size.to_be_bytes());
    }
    octal(&mut h[136..148], mtime.min(MAX_OCTAL_SIZE));
    h[148..156].fill(b' '); // the checksum field counts as spaces while it is summed
    h[156] = b'0'; // regular file
    h[257..263].copy_from_slice(b"ustar\0");
    h[263..265].copy_from_slice(b"00");
    let sum: u32 = h.iter().map(|&b| u32::from(b)).sum();
    h[148..154].copy_from_slice(format!("{sum:06o}").as_bytes());
    h[154] = 0;
    Ok(h)
}

/// Zero bytes that follow a member of `size` bytes.
pub fn padding(size: u64) -> usize {
    ((BLOCK as u64 - size % BLOCK as u64) % BLOCK as u64) as usize
}

/// Zero bytes that end a stream of `written` bytes: two blocks, then up to a full record.
pub fn trailer(written: u64) -> usize {
    let end = written + 2 * BLOCK as u64;
    (end.div_ceil(RECORD) * RECORD - written) as usize
}

/// Zero-padded octal filling `field` up to a terminating NUL.
fn octal(field: &mut [u8], v: u64) {
    let w = field.len() - 1;
    field[..w].copy_from_slice(format!("{v:0w$o}").as_bytes());
    field[w] = 0;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_fields() {
        let h = header("GCF_000005845.2.fna", 4_699_745, 1_797_586_200).unwrap();
        assert_eq!(&h[..19], b"GCF_000005845.2.fna");
        assert_eq!(h[19], 0);
        assert_eq!(&h[100..108], b"0000644\0");
        assert_eq!(&h[124..136], b"00021733141\0");
        assert_eq!(&h[136..148], format!("{:011o}\0", 1_797_586_200u64).as_bytes());
        assert_eq!(h[156], b'0');
        assert_eq!(&h[257..265], b"ustar\x0000");
        // checksum: six octal digits, NUL, space, over the header with that field as spaces
        let stored = u32::from_str_radix(std::str::from_utf8(&h[148..154]).unwrap(), 8).unwrap();
        assert_eq!((h[154], h[155]), (0, b' '));
        let mut blank = h;
        blank[148..156].fill(b' ');
        assert_eq!(stored, blank.iter().map(|&b| u32::from(b)).sum::<u32>());
    }

    #[test]
    fn large_sizes_and_bad_names() {
        let h = header("big", 1 << 40, 0).unwrap();
        assert_eq!(h[124], 0x80);
        assert_eq!(u64::from_be_bytes(h[128..136].try_into().unwrap()), 1 << 40);
        assert_eq!(&header("edge", MAX_OCTAL_SIZE, 0).unwrap()[124..136], b"77777777777\0");
        assert!(header("", 1, 0).is_err());
        assert!(header(&"x".repeat(101), 1, 0).is_err());
        assert!(header(&"x".repeat(100), 1, 0).is_ok());
    }

    #[test]
    fn padding_and_trailer() {
        assert_eq!((padding(0), padding(1), padding(511), padding(512), padding(513)), (0, 511, 1, 0, 511));
        assert_eq!(trailer(0), 10_240);
        assert_eq!(trailer(1_024), 9_216);
        assert_eq!(trailer(9_216), 1_024);
        assert_eq!(trailer(9_728), 10_752); // two end blocks no longer fit in the first record
        for w in (0..40_960u64).step_by(512) {
            assert!(trailer(w) >= 1_024 && (w + trailer(w) as u64).is_multiple_of(RECORD));
        }
    }
}
