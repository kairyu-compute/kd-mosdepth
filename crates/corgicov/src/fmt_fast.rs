//! Fast zero-allocation ASCII integer formatting for high-throughput BED output.

use std::io::Write;

const DEC_DIGITS_LUT: &[u8; 200] = b"\
    0001020304050607080910111213141516171819\
    2021222324252627282930313233343536373839\
    4041424344454647484950515253545556575859\
    6061626364656667686970717273747576777879\
    8081828384858687888990919293949596979899";

#[inline]
pub fn push_u32(buf: &mut Vec<u8>, mut n: u32) {
    if n < 10 {
        buf.push(b'0' + (n as u8));
        return;
    }
    if n < 100 {
        let idx = (n as usize) * 2;
        buf.push(DEC_DIGITS_LUT[idx]);
        buf.push(DEC_DIGITS_LUT[idx + 1]);
        return;
    }
    let mut tmp = [0u8; 10];
    let mut pos = 10usize;
    while n >= 100 {
        let rem = ((n % 100) as usize) * 2;
        n /= 100;
        pos -= 2;
        tmp[pos] = DEC_DIGITS_LUT[rem];
        tmp[pos + 1] = DEC_DIGITS_LUT[rem + 1];
    }
    if n >= 10 {
        let rem = (n as usize) * 2;
        pos -= 2;
        tmp[pos] = DEC_DIGITS_LUT[rem];
        tmp[pos + 1] = DEC_DIGITS_LUT[rem + 1];
    } else {
        pos -= 1;
        tmp[pos] = b'0' + (n as u8);
    }
    buf.extend_from_slice(&tmp[pos..]);
}

#[inline]
pub fn push_i32(buf: &mut Vec<u8>, n: i32) {
    if n < 0 {
        buf.push(b'-');
        push_u32(buf, n.unsigned_abs());
    } else {
        push_u32(buf, n as u32);
    }
}

#[inline]
pub fn push_u64(buf: &mut Vec<u8>, mut n: u64) {
    if n <= u32::MAX as u64 {
        push_u32(buf, n as u32);
        return;
    }
    let mut tmp = [0u8; 20];
    let mut pos = 20usize;
    while n >= 100 {
        let rem = ((n % 100) as usize) * 2;
        n /= 100;
        pos -= 2;
        tmp[pos] = DEC_DIGITS_LUT[rem];
        tmp[pos + 1] = DEC_DIGITS_LUT[rem + 1];
    }
    if n >= 10 {
        let rem = (n as usize) * 2;
        pos -= 2;
        tmp[pos] = DEC_DIGITS_LUT[rem];
        tmp[pos + 1] = DEC_DIGITS_LUT[rem + 1];
    } else {
        pos -= 1;
        tmp[pos] = b'0' + (n as u8);
    }
    buf.extend_from_slice(&tmp[pos..]);
}

/// Append a fixed-precision decimal float matching Nim/libc `format_float(x, ffDecimal, precision)`.
#[inline]
pub fn push_fixed_f64(buf: &mut Vec<u8>, val: f64, precision: usize) {
    // Normalize -0.0 to 0.0 to match standard positive zero formatting.
    let v = if val == 0.0 { 0.0 } else { val };
    let _ = write!(buf, "{v:.precision$}");
}
