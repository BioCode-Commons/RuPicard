//! Google Cloud Storage NIO path construction for a parsed URI.
//! Metadata only. No provider initialization, credentials or network requests.

fn decode(value: &str) -> String {
    let mut result = Vec::with_capacity(value.len());
    let mut bytes = value.as_bytes();
    while let Some((&c, rest)) = bytes.split_first() {
        if c == b'%'
            && rest.len() >= 2
            && let (Some(a), Some(b)) = (
                (rest[0] as char).to_digit(16),
                (rest[1] as char).to_digit(16),
            )
        {
            result.push((a * 16 + b) as u8);
            bytes = &rest[2..];
        } else {
            result.push(c);
            bytes = rest;
        }
    }
    String::from_utf8_lossy(&result).into_owned()
}

fn append_component(out: &mut String, s: &str, allowed: &str) {
    const HEX: &[u8] = b"0123456789ABCDEF";
    for c in s.chars() {
        if c.is_ascii_alphanumeric()
            || "-_.!~*'();&=+$,".contains(c)
            || allowed.contains(c)
            || !c.is_ascii() && !c.is_whitespace() && !c.is_control()
        {
            out.push(c);
        } else {
            for b in c.encode_utf8(&mut [0; 4]).bytes() {
                out.push('%');
                out.push(HEX[usize::from(b >> 4)] as char);
                out.push(HEX[usize::from(b & 15)] as char);
            }
        }
    }
}

fn valid_bucket(bucket: &str) -> bool {
    let bytes = bucket.as_bytes();
    let alnum = |b: u8| b.is_ascii_lowercase() || b.is_ascii_digit();
    bytes.len() >= 3
        && alnum(bytes[0])
        && alnum(bytes[bytes.len() - 1])
        && bytes.iter().all(|&b| alnum(b) || b"-._".contains(&b))
}

/// Java URI treats non-DNS names as registry authorities with no parsed port.
fn server(authority: &str) -> Option<(&str, Option<&str>, Option<u32>)> {
    let (user, server) = authority
        .rsplit_once('@')
        .map_or((None, authority), |(a, b)| (Some(a), b));
    let (host, port) = match server.rsplit_once(':') {
        Some((h, _)) if !h.ends_with(']') && h.contains(':') => (server, None),
        Some((h, "")) => (h, None),
        Some((h, p)) => (
            h,
            Some(p.parse::<u32>().ok().filter(|&n| n <= i32::MAX as u32)?),
        ),
        None => (server, None),
    };
    if host.starts_with('[') && host.ends_with(']') {
        return Some((host, user, port));
    }
    let domain = host.strip_suffix('.').unwrap_or(host);
    if !domain.split('.').all(|p| {
        !p.is_empty()
            && !p.starts_with('-')
            && !p.ends_with('-')
            && p.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
    }) {
        return None;
    }
    Some((host, user, port))
}

/// Return the bucket and its decoded path. Repeated separators in the object
/// key are significant. Provider diagnostics use a URI with its path removed.
pub fn components(uri: &str, decoded_path: Option<&str>) -> Result<(String, String), String> {
    let (scheme, body) = uri
        .split_once(':')
        .ok_or_else(|| "Missing scheme".to_owned())?;
    let (body, fragment) = body
        .split_once('#')
        .map_or((body, None), |(a, b)| (a, Some(b)));
    let (body, query) = if body.starts_with('/') {
        body.split_once('?')
            .map_or((body, None), |(a, b)| (a, Some(b)))
    } else {
        (body, None)
    };
    let authority = body
        .strip_prefix("//")
        .unwrap_or("")
        .split('/')
        .next()
        .unwrap_or("");
    let mut stripped = format!("{scheme}:");
    let mut bucket = String::new();
    let mut unsupported = false;
    if !authority.is_empty() {
        stripped.push_str("//");
        if let Some((host, user, port)) = server(authority) {
            if let Some(user) = user {
                unsupported |= !user.is_empty();
                append_component(&mut stripped, &decode(user), ":");
                stripped.push('@');
            }
            stripped.push_str(host);
            if let Some(port) = port {
                unsupported = true;
                stripped.push_str(&format!(":{port}"));
            }
            bucket = stripped[scheme.len() + 3..].to_string();
        } else {
            bucket = decode(authority);
            append_component(&mut stripped, &bucket, ":[]@");
        }
    }
    for (sep, value) in [('?', query), ('#', fragment)] {
        if let Some(value) = value {
            unsupported |= !value.is_empty();
            stripped.push(sep);
            append_component(&mut stripped, &decode(value), ":@/?[]");
        }
    }
    if bucket.is_empty() {
        if query.is_none() {
            return Err(format!(
                "Expected scheme-specific part at index {}: {stripped}",
                scheme.len() + 1
            ));
        }
        return Err(format!("gs:// URIs must have a host: {stripped}"));
    }
    if unsupported {
        return Err(format!(
            "GCS FileSystem URIs mustn't have: port, userinfo, query, or fragment: {stripped}"
        ));
    }
    if !valid_bucket(&bucket) {
        return Err(format!(
            "Invalid bucket name: '{bucket}'. Google Cloud Storage bucket names must contain only lowercase letters, numbers, dashes (-), underscores (_), and dots (.). Bucket names must start and end with a number or a letter. See the following page for more details: https://developers.google.com/storage/docs/bucketnaming"
        ));
    }
    Ok((bucket, decoded_path.unwrap_or("").to_owned()))
}

/// Build a URI from a provider path. GCS keeps repeated separators in keys.
pub fn uri(bucket: &str, path: &str) -> String {
    let mut out = String::from("gs://");
    append_component(&mut out, bucket, ":[]@");
    if !path.starts_with('/') {
        out.push('/');
    }
    append_component(&mut out, path, "/:@");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn object_names_preserve_separators() {
        assert_eq!(
            components("gs://a_b/x//y%20z/", Some("/x//y z/")).unwrap(),
            ("a_b".into(), "/x//y z/".into())
        );
        assert_eq!(
            components("GS://abc", Some("")).unwrap(),
            ("abc".into(), String::new())
        );
    }
    #[test]
    fn provider_validates_the_stripped_uri() {
        assert!(
            components("gs://abc:404/path", Some("/path"))
                .unwrap_err()
                .ends_with(": gs://abc:404")
        );
        assert!(
            components("gs://ABC/path", Some("/path"))
                .unwrap_err()
                .starts_with("Invalid bucket name: 'ABC'")
        );
        assert_eq!(
            components("gs:///path", Some("/path")).unwrap_err(),
            "Expected scheme-specific part at index 3: gs:"
        );
    }

    #[test]
    fn object_uri_escapes_percent_signs() {
        assert_eq!(uri("bucket", "alpha//"), "gs://bucket/alpha//");
        assert_eq!(uri("bucket", "/a%20b/ #?"), "gs://bucket/a%2520b/%20%23%3F");
    }
}
