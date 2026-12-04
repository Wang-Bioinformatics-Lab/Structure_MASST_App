//! Python's text formatting, for pages built here that the Python tools built
//! before (GeoMASST's map): numbers print as `repr`, `format(x, ".1f")`, `"%.6g"`,
//! `f"{n:,}"` and `round(x, n)` do, strings escape as `html.escape` and
//! `json.dumps` do, so the documents come out the same.

use serde_json::Value;

/// Python's `repr(float)`: the shortest digits that read back as the same float,
/// in scientific notation below 1e-4 and from 1e16.
pub fn repr(f: f64) -> String {
    if f.is_nan() {
        return "nan".into();
    }
    if f.is_infinite() {
        return if f > 0.0 { "inf".into() } else { "-inf".into() };
    }
    if f == 0.0 {
        return if f.is_sign_negative() { "-0.0".into() } else { "0.0".into() };
    }
    // shortest round-trip digits and the decimal exponent
    let sci = format!("{:e}", f); // e.g. "-1.2345e-5"
    let (mant, exp) = sci.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let sign = if neg { "-" } else { "" };
    if exp < -4 || exp >= 16 {
        let m = if digits.len() > 1 { format!("{}.{}", &digits[..1], &digits[1..]) } else { digits.clone() };
        return format!("{sign}{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs());
    }
    let s = if exp >= 0 {
        let e = exp as usize;
        if digits.len() > e + 1 {
            format!("{}.{}", &digits[..=e], &digits[e + 1..])
        } else {
            format!("{}{}.0", digits, "0".repeat(e + 1 - digits.len()))
        }
    } else {
        format!("0.{}{}", "0".repeat((-exp - 1) as usize), digits)
    };
    format!("{sign}{s}")
}

/// `format(x, ".Nf")`.
pub fn fixed(f: f64, prec: usize) -> String {
    if f.is_nan() {
        return "nan".into();
    }
    if f.is_infinite() {
        return if f > 0.0 { "inf".into() } else { "-inf".into() };
    }
    format!("{:.*}", prec, f)
}

/// `format(x, ".Ng")` / `"%.Ng" % x`.
pub fn general(f: f64, prec: usize) -> String {
    if f.is_nan() {
        return "nan".into();
    }
    if f.is_infinite() {
        return if f > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let p = prec.max(1);
    if f == 0.0 {
        return if f.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    // the exponent after rounding to p significant digits
    let sci = format!("{:.*e}", p - 1, f);
    let (mant, exp) = sci.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    if exp < -4 || exp >= p as i32 {
        let mant = trim_zeros(mant);
        format!("{mant}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        let decimals = (p as i32 - 1 - exp).max(0) as usize;
        trim_zeros(&format!("{:.*}", decimals, f)).to_string()
    }
}

fn trim_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

/// `f"{n:,}"` for an integer.
pub fn thousands(n: i64) -> String {
    let s = n.unsigned_abs().to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3 + 1);
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    if n < 0 {
        format!("-{out}")
    } else {
        out
    }
}

/// `round(x, n)`: the float nearest to x rounded to n decimals, correctly rounded.
pub fn round(f: f64, n: usize) -> f64 {
    if !f.is_finite() {
        return f;
    }
    format!("{:.*}", n, f).parse().unwrap_or(f)
}

/// `html.escape(s, quote=True)`.
pub fn escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#x27;"),
            c => out.push(c),
        }
    }
    out
}

/// A JSON string as `json.dumps` writes it.
pub fn json_str(s: &str, ensure_ascii: bool) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c if ensure_ascii && (c as u32) > 0x7e => {
                let mut buf = [0u16; 2];
                for unit in c.encode_utf16(&mut buf) {
                    out.push_str(&format!("\\u{:04x}", unit));
                }
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// `json.dumps(v)` (`compact`: separators=(",", ":")); objects keep their order.
pub fn json_dumps(v: &Value, ensure_ascii: bool, compact: bool) -> String {
    let mut out = String::new();
    write_json(&mut out, v, ensure_ascii, compact);
    out
}

fn write_json(out: &mut String, v: &Value, ensure_ascii: bool, compact: bool) {
    let (item, kv) = if compact { (",", ":") } else { (", ", ": ") };
    match v {
        Value::Null => out.push_str("null"),
        Value::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        Value::Number(n) => {
            if n.is_f64() {
                let f = n.as_f64().unwrap_or(f64::NAN);
                out.push_str(&if f.is_nan() {
                    "NaN".into()
                } else if f.is_infinite() {
                    if f > 0.0 { "Infinity".into() } else { "-Infinity".into() }
                } else {
                    repr(f)
                });
            } else {
                out.push_str(&n.to_string());
            }
        }
        Value::String(s) => out.push_str(&json_str(s, ensure_ascii)),
        Value::Array(a) => {
            out.push('[');
            for (i, x) in a.iter().enumerate() {
                if i > 0 {
                    out.push_str(item);
                }
                write_json(out, x, ensure_ascii, compact);
            }
            out.push(']');
        }
        Value::Object(o) => {
            out.push('{');
            for (i, (k, x)) in o.iter().enumerate() {
                if i > 0 {
                    out.push_str(item);
                }
                out.push_str(&json_str(k, ensure_ascii));
                out.push_str(kv);
                write_json(out, x, ensure_ascii, compact);
            }
            out.push('}');
        }
    }
}

/// A float as a JSON number the way Python writes it (1.0 stays 1.0).
pub fn json_f64(f: f64) -> Value {
    serde_json::Number::from_f64(f).map(Value::Number).unwrap_or(Value::Null)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn numbers_print_like_python() {
        for (f, s) in [
            (0.1, "0.1"),
            (1.0, "1.0"),
            (-2.5, "-2.5"),
            (1e-5, "1e-05"),
            (1.5e-4, "0.00015"),
            (1e16, "1e+16"),
            (123456789012345678.0, "1.2345678901234568e+17"),
            (1234567.0, "1234567.0"),
            (0.30000000000000004, "0.30000000000000004"),
            (-0.0, "-0.0"),
        ] {
            assert_eq!(repr(f), s, "repr({f})");
        }
        assert_eq!(general(1523520000.0, 6), "1.52352e+09");
        assert_eq!(general(12.5, 6), "12.5");
        assert_eq!(general(100.0, 6), "100");
        assert_eq!(general(0.0001234, 6), "0.0001234");
        assert_eq!(general(0.00001234, 6), "1.234e-05");
        assert_eq!(general(-3.0, 6), "-3");
        assert_eq!(general(999999.5, 6), "1e+06");
        assert_eq!(fixed(2.675, 2), "2.67");
        assert_eq!(fixed(0.125, 2), "0.12");
        assert_eq!(fixed(48.25, 1), "48.2");
        assert_eq!(thousands(1234567), "1,234,567");
        assert_eq!(thousands(999), "999");
        assert_eq!(thousands(-1000), "-1,000");
        assert_eq!(round(2.675, 2), 2.67);
        assert_eq!(round(0.5, 0), 0.0);
        assert_eq!(round(1.5, 0), 2.0);
        assert_eq!(escape("a<b>&\"c'"), "a&lt;b&gt;&amp;&quot;c&#x27;");
    }

    #[test]
    fn json_like_python() {
        let v = json!({"a": [1, 2.0, "Δ x"], "b": null, "c": {"d": true}});
        assert_eq!(json_dumps(&v, true, false), r#"{"a": [1, 2.0, "\u0394 x"], "b": null, "c": {"d": true}}"#);
        assert_eq!(json_dumps(&v, false, true), r#"{"a":[1,2.0,"Δ x"],"b":null,"c":{"d":true}}"#);
        assert_eq!(json_str("😀", true), r#""\ud83d\ude00""#);
        assert_eq!(json_str("\u{7f}", true), "\"\\u007f\"");
    }
}
