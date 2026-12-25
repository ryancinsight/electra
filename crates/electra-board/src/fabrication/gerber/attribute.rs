use std::borrow::Cow;

/// Decode one field of an X2 attribute. The writer replaces the characters that end a field or
/// a command, and usually all that are not ASCII, by `\uXXXX` or `\UXXXXXXXX`. Two escapes can
/// form a UTF-16 surrogate pair.
///
/// Returns `None` for a broken escape.
pub(super) fn unescape(field: &str) -> Option<Cow<'_, str>> {
    let Some((plain, mut rest)) = field.split_once('\\') else {
        return Some(Cow::Borrowed(field));
    };
    let mut value = plain.to_owned();
    loop {
        let (mut code, mut tail) = code_point(rest)?;
        if (0xD800..0xDC00).contains(&code) {
            let (low, next) = code_point(tail.strip_prefix('\\')?)?;
            let low = low.checked_sub(0xDC00).filter(|&low| low < 0x400)?;
            (code, tail) = (0x10000 + ((code - 0xD800) << 10) + low, next);
        }
        value.push(char::from_u32(code)?);
        let Some((plain, next)) = tail.split_once('\\') else {
            value.push_str(tail);
            return Some(Cow::Owned(value));
        };
        value.push_str(plain);
        rest = next;
    }
}

/// Number of the escape after its backslash, and the text that follows it.
fn code_point(text: &str) -> Option<(u32, &str)> {
    let digits = match text.as_bytes().first()? {
        b'u' => 4,
        b'U' => 8,
        _ => return None,
    };
    let code = text.get(1..=digits)?;
    let hexadecimal = code.bytes().all(|byte| byte.is_ascii_hexdigit());
    hexadecimal.then(|| Some((u32::from_str_radix(code, 16).ok()?, &text[digits + 1..])))?
}
