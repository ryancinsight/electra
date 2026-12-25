use std::borrow::Cow;

/// Decode one field of an X2 attribute. The writer replaces the characters that end a field or
/// a command, and usually all that are not ASCII, by `\uXXXX` or `\UXXXXXXXX`.
///
/// Returns `None` for a broken escape.
pub(super) fn unescape(field: &str) -> Option<Cow<'_, str>> {
    let Some((plain, mut rest)) = field.split_once('\\') else {
        return Some(Cow::Borrowed(field));
    };
    let mut value = plain.to_owned();
    loop {
        let digits = match rest.as_bytes().first()? {
            b'u' => 4,
            b'U' => 8,
            _ => return None,
        };
        let code = rest.get(1..=digits)?;
        if !code.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            return None;
        }
        value.push(char::from_u32(u32::from_str_radix(code, 16).ok()?)?);
        let tail = &rest[digits + 1..];
        let Some((plain, next)) = tail.split_once('\\') else {
            value.push_str(tail);
            return Some(Cow::Owned(value));
        };
        value.push_str(plain);
        rest = next;
    }
}
