///|
/// Pure-MoonBit fail-closed text decoder for raw `Bytes`.
///
/// Supports:
/// - UTF-8 (with or without `EF BB BF` BOM)
/// - UTF-16 LE with `FF FE` BOM
/// - UTF-16 BE with `FE FF` BOM
///
/// Fails closed on:
/// - payloads exceeding `MAX_INPUT_BYTES` (16 MiB)
/// - invalid or overlong UTF-8 byte sequences
/// - lone UTF-16 surrogates or UTF-8-encoded surrogate code points
/// - truncated odd-length UTF-16 byte streams
/// - embedded NUL (`U+0000`) code units
pub fn decode_text_bytes(bytes : Bytes) -> Result[String, SpectrumError] {
  let len = bytes.length()
  if len > MAX_INPUT_BYTES {
    return Err(SizeLimitExceeded(len, MAX_INPUT_BYTES))
  }
  if len == 0 {
    return Ok("")
  }
  // Check UTF-16 LE BOM: FF FE
  if len >= 2 && bytes[0].to_int() == 0xFF && bytes[1].to_int() == 0xFE {
    return decode_utf16_bytes(bytes, 2, true)
  }
  // Check UTF-16 BE BOM: FE FF
  if len >= 2 && bytes[0].to_int() == 0xFE && bytes[1].to_int() == 0xFF {
    return decode_utf16_bytes(bytes, 2, false)
  }
  // Check UTF-8 BOM: EF BB BF
  let start = if len >= 3 &&
    bytes[0].to_int() == 0xEF &&
    bytes[1].to_int() == 0xBB &&
    bytes[2].to_int() == 0xBF {
    3
  } else {
    0
  }
  decode_utf8_bytes(bytes, start)
}

///|
fn decode_utf16_bytes(
  bytes : Bytes,
  start : Int32,
  little_endian : Bool,
) -> Result[String, SpectrumError] {
  let len = bytes.length()
  let payload = len - start
  if payload % 2 != 0 {
    return Err(
      EncodingError(
        "truncated odd-length UTF-16 byte stream (\{payload} bytes)",
      ),
    )
  }
  let buf = StringBuilder()
  let mut i = start
  while i < len {
    let b0 = bytes[i].to_int()
    let b1 = bytes[i + 1].to_int()
    let unit = if little_endian { b0 | (b1 << 8) } else { (b0 << 8) | b1 }
    if unit == 0 {
      return Err(
        EncodingError("embedded NUL code unit in UTF-16 stream at byte \{i}"),
      )
    }
    if unit >= 0xD800 && unit <= 0xDBFF {
      // High surrogate: must be followed by low surrogate
      if i + 3 >= len {
        return Err(
          EncodingError("truncated UTF-16 high surrogate at byte \{i}"),
        )
      }
      let nb0 = bytes[i + 2].to_int()
      let nb1 = bytes[i + 3].to_int()
      let low = if little_endian { nb0 | (nb1 << 8) } else { (nb0 << 8) | nb1 }
      if low < 0xDC00 || low > 0xDFFF {
        return Err(EncodingError("lone UTF-16 high surrogate at byte \{i}"))
      }
      let cp = 0x10000 + ((unit - 0xD800) << 10) + (low - 0xDC00)
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError("invalid Unicode scalar U+\{cp} at byte \{i}"),
          )
      }
      i = i + 4
    } else if unit >= 0xDC00 && unit <= 0xDFFF {
      return Err(EncodingError("lone UTF-16 low surrogate at byte \{i}"))
    } else {
      match unit.to_char() {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError("invalid UTF-16 code unit \{unit} at byte \{i}"),
          )
      }
      i = i + 2
    }
  }
  Ok(buf.to_string())
}

///|
fn decode_utf8_bytes(
  bytes : Bytes,
  start : Int32,
) -> Result[String, SpectrumError] {
  let len = bytes.length()
  let buf = StringBuilder()
  let mut i = start
  while i < len {
    let b0 = bytes[i].to_int()
    if b0 == 0 {
      return Err(
        EncodingError("embedded NUL byte in UTF-8 stream at byte \{i}"),
      )
    }
    if b0 < 0x80 {
      match b0.to_char() {
        Some(ch) => buf.write_char(ch)
        None => return Err(EncodingError("invalid ASCII byte at \{i}"))
      }
      i = i + 1
    } else if b0 >= 0xC2 && b0 <= 0xDF {
      if i + 1 >= len {
        return Err(
          EncodingError("truncated 2-byte UTF-8 sequence at byte \{i}"),
        )
      }
      let b1 = bytes[i + 1].to_int()
      if (b1 & 0xC0) != 0x80 {
        return Err(
          EncodingError("invalid UTF-8 continuation byte at byte \{i + 1}"),
        )
      }
      let cp = ((b0 & 0x1F) << 6) | (b1 & 0x3F)
      if cp < 0x80 {
        return Err(EncodingError("overlong 2-byte UTF-8 sequence at byte \{i}"))
      }
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None => return Err(EncodingError("invalid Unicode scalar at byte \{i}"))
      }
      i = i + 2
    } else if b0 >= 0xE0 && b0 <= 0xEF {
      if i + 2 >= len {
        return Err(
          EncodingError("truncated 3-byte UTF-8 sequence at byte \{i}"),
        )
      }
      let b1 = bytes[i + 1].to_int()
      let b2 = bytes[i + 2].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 {
        return Err(
          EncodingError(
            "invalid UTF-8 continuation byte in 3-byte sequence at byte \{i}",
          ),
        )
      }
      let cp = ((b0 & 0x0F) << 12) | ((b1 & 0x3F) << 6) | (b2 & 0x3F)
      if cp < 0x800 {
        return Err(EncodingError("overlong 3-byte UTF-8 sequence at byte \{i}"))
      }
      if cp >= 0xD800 && cp <= 0xDFFF {
        return Err(
          EncodingError("UTF-16 surrogate encoded in UTF-8 at byte \{i}"),
        )
      }
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None => return Err(EncodingError("invalid Unicode scalar at byte \{i}"))
      }
      i = i + 3
    } else if b0 >= 0xF0 && b0 <= 0xF4 {
      if i + 3 >= len {
        return Err(
          EncodingError("truncated 4-byte UTF-8 sequence at byte \{i}"),
        )
      }
      let b1 = bytes[i + 1].to_int()
      let b2 = bytes[i + 2].to_int()
      let b3 = bytes[i + 3].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 || (b3 & 0xC0) != 0x80 {
        return Err(
          EncodingError(
            "invalid UTF-8 continuation byte in 4-byte sequence at byte \{i}",
          ),
        )
      }
      let cp = ((b0 & 0x07) << 18) |
        ((b1 & 0x3F) << 12) |
        ((b2 & 0x3F) << 6) |
        (b3 & 0x3F)
      if cp < 0x10000 || cp > 0x10FFFF {
        return Err(
          EncodingError("overlong or out-of-range 4-byte UTF-8 at byte \{i}"),
        )
      }
      match cp.to_char() {
        Some(ch) => buf.write_char(ch)
        None => return Err(EncodingError("invalid Unicode scalar at byte \{i}"))
      }
      i = i + 4
    } else {
      return Err(EncodingError("invalid UTF-8 lead byte \{b0} at byte \{i}"))
    }
  }
  Ok(buf.to_string())
}
