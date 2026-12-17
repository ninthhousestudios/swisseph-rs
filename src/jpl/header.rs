// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! JPL DE binary file header parsing.
//!
//! Low-level internals; exposed for golden tests and advanced use.

use crate::error::Error;

/// Byte order of a JPL DE file, detected by plausibility-testing the segment length.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ByteOrder {
    /// File stores multi-byte integers and floats in little-endian order.
    Little,
    /// File stores multi-byte integers and floats in big-endian order.
    Big,
}

impl ByteOrder {
    /// Decode a 4-byte integer according to this byte order.
    pub fn read_i32(self, bytes: [u8; 4]) -> i32 {
        match self {
            Self::Little => i32::from_le_bytes(bytes),
            Self::Big => i32::from_be_bytes(bytes),
        }
    }

    /// Decode an 8-byte float according to this byte order.
    pub fn read_f64(self, bytes: [u8; 8]) -> f64 {
        match self {
            Self::Little => f64::from_le_bytes(bytes),
            Self::Big => f64::from_be_bytes(bytes),
        }
    }
}

/// Internal: cursor over a JPL file's byte slice used while parsing the header.
pub(super) struct Reader<'a> {
    /// Internal: full file byte slice being read from.
    pub(super) data: &'a [u8],
    /// Internal: current read offset into `data`.
    pub(super) pos: usize,
    /// Internal: byte order to apply when decoding multi-byte values.
    pub(super) order: ByteOrder,
}

impl<'a> Reader<'a> {
    /// Internal: create a reader starting at byte offset `pos`.
    pub(super) fn new(data: &'a [u8], pos: usize, order: ByteOrder) -> Self {
        Self { data, pos, order }
    }

    /// Internal: check that at least `n` bytes remain from the current position.
    pub(super) fn ensure(&self, n: usize) -> Result<(), Error> {
        if self.pos + n > self.data.len() {
            Err(Error::FileFormat("unexpected end of file".into()))
        } else {
            Ok(())
        }
    }

    /// Internal: read and advance past a 4-byte integer.
    pub(super) fn read_i32(&mut self) -> Result<i32, Error> {
        self.ensure(4)?;
        let bytes: [u8; 4] = self.data[self.pos..self.pos + 4].try_into().unwrap();
        self.pos += 4;
        Ok(self.order.read_i32(bytes))
    }

    /// Internal: read and advance past an 8-byte float.
    pub(super) fn read_f64(&mut self) -> Result<f64, Error> {
        self.ensure(8)?;
        let bytes: [u8; 8] = self.data[self.pos..self.pos + 8].try_into().unwrap();
        self.pos += 8;
        Ok(self.order.read_f64(bytes))
    }
}

/// Parsed header of a JPL DE ephemeris file: constants, body coefficient layout, and record sizing.
pub struct JplHeader {
    /// Byte order of the file.
    pub byte_order: ByteOrder,
    /// Ephemeris start JD, end JD, and segment length in days.
    pub ss: [f64; 3],
    /// Astronomical unit, in kilometers.
    pub au: f64,
    /// Earth/Moon mass ratio.
    pub emrat: f64,
    /// JPL DE number identifying this ephemeris (e.g. 405, 406, 441).
    pub denum: i32,
    /// Number of constants defined in the file.
    pub ncon: i32,
    /// Per-body Chebyshev layout table: for each of 13 bodies, `[coefficient offset, ncf, na]`.
    pub ipt: [i32; 39],
    /// Size of one data record, in doubles.
    pub ksize: usize,
    /// Size of one data record, in bytes (`4 * ksize`).
    pub irecsz: usize,
    /// Number of coefficient doubles per data record (`ksize / 2`).
    pub ncoeffs: usize,
}

/// Detect byte order by reading ss[2] (segment length in days) at file offset 2668.
/// JPL files have no magic number; endianness is detected by value plausibility.
/// ss[2] must lie in [1.0, 200.0] days. (swejpl.c:217–226)
fn detect_byte_order(data: &[u8]) -> Result<ByteOrder, Error> {
    if data.len() < 2676 {
        return Err(Error::FileFormat("file too short for JPL header".into()));
    }
    // ss[2] starts at offset 2652 + 2*8 = 2668
    let b: [u8; 8] = data[2668..2676].try_into().unwrap();
    let ss2_le = f64::from_le_bytes(b);
    if (1.0..=200.0).contains(&ss2_le) {
        return Ok(ByteOrder::Little);
    }
    let ss2_be = f64::from_be_bytes(b);
    if (1.0..=200.0).contains(&ss2_be) {
        return Ok(ByteOrder::Big);
    }
    Err(Error::FileFormat(
        "cannot detect byte order: JPL ss[2] implausible in both endiannesses".into(),
    ))
}

/// Compute ksize from ipt[]. (swejpl.c:275–291)
fn compute_ksize(ipt: &[i32; 39]) -> Result<usize, Error> {
    let mut kmx = 0i32;
    let mut khi = 0usize;
    for i in 0..13usize {
        if ipt[i * 3] > kmx {
            kmx = ipt[i * 3];
            khi = i + 1; // 1-based
        }
    }
    if khi == 0 {
        return Err(Error::FileFormat(
            "JPL ipt table has all-zero offsets".into(),
        ));
    }
    // khi==12 → nutations (2 components); all others → 3 components
    let nd = if khi == 12 { 2i64 } else { 3i64 };
    let k1 = khi * 3; // 1-based, so ipt[k1-3] = ipt[(khi-1)*3] = body's starting offset
    // i64: ncf is at most MAX_NCF here, but na is an unchecked i32.
    let [start, ncf, na] = [ipt[k1 - 3], ipt[k1 - 2], ipt[k1 - 1]].map(i64::from);
    let mut ksize = (start + nd * ncf * na - 1) * 2;
    if ksize == 1546 {
        ksize = 1652; // DE102: padded to match DE200 record size
    }
    if !(1000..=3000).contains(&ksize) {
        return Err(Error::FileFormat(format!(
            "computed JPL ksize {ksize} out of range [1000, 3000]"
        )));
    }
    Ok(ksize as usize)
}

/// Every body's coefficients must lie inside the record (swejpl.c `fsizer`, since 3.02.00).
/// Nutations (11) and librations (12) may be absent: offset or ncf 0 (DE406 has a nutation
/// offset with ncf 0). C skips the check for any body with a 0 there; `state` reads bodies
/// 0..=10 without testing for it, so here they must be present.
fn check_pointers(ipt: &[i32; 39], ksize: usize) -> Result<(), Error> {
    for i in 0..13usize {
        let [start, ncf, na] = [ipt[i * 3], ipt[i * 3 + 1], ipt[i * 3 + 2]].map(i64::from);
        if i > 10 && ncf == 0 {
            continue;
        }
        let absent = i > 10 && start == 0;
        let ncm = if i == 11 { 2 } else { 3 };
        if !(1..=super::interp::MAX_NCF as i64).contains(&ncf)
            || !(1..=1000).contains(&na)
            || !absent && (start < 1 || start - 1 + ncm * ncf * na > ksize as i64 / 2)
        {
            return Err(Error::FileFormat(format!(
                "JPL ephemeris file is corrupt: invalid coefficient pointers for body {i} \
                 (offset {start}, ncf {ncf}, na {na})"
            )));
        }
    }
    Ok(())
}

/// Parse the JPL DE file header from the mmap'd bytes. (swejpl.c:189–328, 668–730)
///
/// Record 0 layout (byte offsets):
///   0–251:   title (252 bytes)
///   252–2651: constant names (2400 bytes)
///   2652–2675: ss[3] (3 × f64)
///   2676–2679: ncon (i32)
///   2680–2687: au (f64)
///   2688–2695: emrat (f64)
///   2696–2839: ipt[0..35] (36 × i32)
///   2840–2843: numde (i32)
///   2844–2855: lpt[0..2] → ipt[36..38] (3 × i32)
pub(super) fn parse_header(data: &[u8]) -> Result<JplHeader, Error> {
    let byte_order = detect_byte_order(data)?;

    // Start reading at offset 2652 (after title + cnam blocks)
    let mut r = Reader::new(data, 2652, byte_order);

    let ss = [r.read_f64()?, r.read_f64()?, r.read_f64()?];
    let ncon = r.read_i32()?;
    let au = r.read_f64()?;
    let emrat = r.read_f64()?;

    let mut ipt = [0i32; 39];
    for item in ipt[..36].iter_mut() {
        *item = r.read_i32()?;
    }
    let denum = r.read_i32()?;
    for item in ipt[36..].iter_mut() {
        *item = r.read_i32()?; // lpt → ipt[36..38]
    }

    // Validate ss[0] and ss[1] plausibility (swejpl.c:228–236)
    const JD_MIN: f64 = -5_583_942.0;
    const JD_MAX: f64 = 9_025_909.0;
    if !(JD_MIN..=JD_MAX).contains(&ss[0]) {
        return Err(Error::FileFormat(format!(
            "JPL ss[0]={} outside plausibility range",
            ss[0]
        )));
    }
    if !(JD_MIN..=JD_MAX).contains(&ss[1]) {
        return Err(Error::FileFormat(format!(
            "JPL ss[1]={} outside plausibility range",
            ss[1]
        )));
    }

    if ss[0] >= ss[1] {
        return Err(Error::FileFormat(format!(
            "JPL start date {} is not before its end date {}",
            ss[0], ss[1]
        )));
    }

    // interp() uses fixed-size [f64; MAX_NCF] Chebyshev buffers; reject any file
    // whose coefficient count per component exceeds that. (DE441 max ncf = 14.)
    for i in 0..13usize {
        let ncf = ipt[i * 3 + 1];
        if ncf as usize > super::interp::MAX_NCF {
            return Err(Error::FileFormat(format!(
                "JPL ncf {ncf} for body {i} exceeds supported maximum {}",
                super::interp::MAX_NCF
            )));
        }
    }

    let ksize = compute_ksize(&ipt)?;
    check_pointers(&ipt, ksize)?;
    let irecsz = 4 * ksize;
    let ncoeffs = ksize / 2;

    Ok(JplHeader {
        byte_order,
        ss,
        au,
        emrat,
        denum,
        ncon,
        ipt,
        ksize,
        irecsz,
        ncoeffs,
    })
}

/// Validate the file length against the expected size derived from the header.
/// Accepts the exact expected size or expected + one extra record. (swejpl.c:732–762)
pub(super) fn validate_file_length(data: &[u8], header: &JplHeader) -> Result<(), Error> {
    let nseg = ((header.ss[1] - header.ss[0]) / header.ss[2]).round() as usize;

    // Sum coefficient doubles for all 13 bodies (nutations have 2 components, rest 3)
    let mut expected_doubles: usize = 0;
    for i in 0..13usize {
        let k = if i == 11 { 2usize } else { 3usize };
        let ncf = header.ipt[i * 3 + 1] as usize;
        let na = header.ipt[i * 3 + 2] as usize;
        expected_doubles += ncf * na * k * nseg;
    }
    expected_doubles += 2 * nseg; // buf[0] and buf[1] (segment start/end JD) per record

    let expected_bytes = expected_doubles * 8 + 2 * header.ksize * 4;
    let actual = data.len();

    if actual != expected_bytes && actual != expected_bytes + header.ksize * 4 {
        return Err(Error::FileFormat(format!(
            "JPL file length mismatch: expected {} or {}, got {}",
            expected_bytes,
            expected_bytes + header.ksize * 4,
            actual,
        )));
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Error, parse_header};

    /// DE441's layout: offset, ncf, na per body.
    const IPT: [i32; 39] = [
        3, 14, 4, 171, 10, 2, 231, 13, 2, 309, 11, 1, 342, 8, 1, 366, 7, 1, 387, 6, 1, 405, 6, 1,
        423, 6, 1, 441, 13, 8, 753, 11, 2, 819, 10, 4, 899, 10, 4,
    ];

    fn header(ss: [f64; 3], ipt: &[i32; 39]) -> Vec<u8> {
        let mut v = vec![0u8; 2652];
        for x in ss {
            v.extend(x.to_le_bytes());
        }
        v.extend(0i32.to_le_bytes());
        v.extend(149_597_870.7f64.to_le_bytes());
        v.extend(81.3f64.to_le_bytes());
        for x in &ipt[..36] {
            v.extend(x.to_le_bytes());
        }
        v.extend(441i32.to_le_bytes());
        for x in &ipt[36..] {
            v.extend(x.to_le_bytes());
        }
        v
    }

    const SS: [f64; 3] = [2_305_424.5, 2_513_392.5, 32.0];

    #[test]
    fn intact_header_parses() {
        let h = parse_header(&header(SS, &IPT)).expect("valid header");
        assert_eq!(h.ksize, 2036);
        // DE406: a nutation offset with ncf 0, no librations.
        let mut ipt = IPT;
        ipt[33..].copy_from_slice(&[819, 0, 0, 0, 0, 0]);
        parse_header(&header(SS, &ipt)).expect("absent nutations and librations");
    }

    #[test]
    fn damaged_header_is_an_error() {
        // (index into ipt, value): offsets, ncf and na out of the record or negative.
        let damage = [
            (0, 0),
            (0, -5),
            (0, i32::MIN),
            (27, 1300),
            (28, 19),
            (28, 0),
            (29, 0),
            (29, -8),
            (29, i32::MAX),
            (30, -1),
            (34, -1),
            (35, i32::MAX),
            (36, i32::MAX),
            (38, i32::MAX),
        ];
        for (i, v) in damage {
            let mut ipt = IPT;
            ipt[i] = v;
            assert!(
                matches!(parse_header(&header(SS, &ipt)), Err(Error::FileFormat(_))),
                "ipt[{i}] = {v}"
            );
        }
        for ss in [
            [SS[1], SS[0], 32.0],
            [f64::NAN, SS[1], 32.0],
            [SS[0], f64::NAN, 32.0],
        ] {
            assert!(
                matches!(parse_header(&header(ss, &IPT)), Err(Error::FileFormat(_))),
                "{ss:?}"
            );
        }
    }
}
