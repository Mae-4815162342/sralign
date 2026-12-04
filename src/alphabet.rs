//! Nucleotide encoding helpers.
//!
//! Internal 2-bit codes: A=0, C=1, G=2, T=3, anything else (N, IUPAC) = 4.
//! Reference windows may additionally contain 5 = "outside of the chromosome".

pub const A: u8 = 0;
pub const C: u8 = 1;
pub const G: u8 = 2;
pub const T: u8 = 3;
pub const N: u8 = 4;
/// Out-of-bounds marker used for reference windows that overhang a chromosome end.
pub const OOB: u8 = 5;

static ENC: [u8; 256] = {
    let mut t = [N; 256];
    t[b'A' as usize] = A;
    t[b'a' as usize] = A;
    t[b'C' as usize] = C;
    t[b'c' as usize] = C;
    t[b'G' as usize] = G;
    t[b'g' as usize] = G;
    t[b'T' as usize] = T;
    t[b't' as usize] = T;
    t[b'U' as usize] = T;
    t[b'u' as usize] = T;
    t
};

pub const DEC: [u8; 6] = [b'A', b'C', b'G', b'T', b'N', b'N'];

#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    ENC[b as usize]
}

pub fn encode_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(seq.iter().map(|&b| ENC[b as usize]));
}

#[inline(always)]
pub fn comp(c: u8) -> u8 {
    if c < 4 {
        3 - c
    } else {
        c
    }
}

/// Reverse complement of an encoded sequence.
pub fn revcomp_into(codes: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.extend(codes.iter().rev().map(|&c| comp(c)));
}

/// Reverse complement of an ASCII sequence (used for SAM SEQ of reverse-strand hits).
pub fn revcomp_ascii(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rc() {
        let mut e = Vec::new();
        encode_into(b"ACGTN", &mut e);
        let mut r = Vec::new();
        revcomp_into(&e, &mut r);
        assert_eq!(r, vec![N, A, C, G, T]);
        assert_eq!(revcomp_ascii(b"AACGN"), b"NCGTT".to_vec());
    }
}
