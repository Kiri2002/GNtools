#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Json {
    Null,
    Bool(bool),
    Number(String),
    String(String),
    Array(Vec<Json>),
    Object(Vec<(String, Json)>),
}

impl Json {
    pub(crate) fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Object(entries) => entries
                .iter()
                .find(|(candidate, _value)| candidate == key)
                .map(|(_key, value)| value),
            _ => None,
        }
    }

    pub(crate) fn as_str(&self) -> Option<&str> {
        match self {
            Json::String(value) => Some(value),
            _ => None,
        }
    }

    pub(crate) fn as_array(&self) -> Option<&[Json]> {
        match self {
            Json::Array(values) => Some(values),
            _ => None,
        }
    }

    pub(crate) fn scalar_string(&self) -> Option<String> {
        match self {
            Json::String(value) | Json::Number(value) => Some(value.clone()),
            _ => None,
        }
    }
}

pub(crate) fn parse(text: &str) -> Result<Json, String> {
    let mut parser = Parser {
        bytes: text.as_bytes(),
        index: 0,
    };
    let value = parser.parse_value(0)?;
    parser.skip_whitespace();
    if parser.index != parser.bytes.len() {
        return Err(format!(
            "unexpected trailing JSON data at byte {}",
            parser.index
        ));
    }
    Ok(value)
}

pub(crate) fn to_pretty(value: &Json) -> String {
    let mut output = String::new();
    write_pretty(value, 0, &mut output);
    output
}

fn write_indent(depth: usize, output: &mut String) {
    for _ in 0..depth {
        output.push_str("    ");
    }
}

fn write_escaped(text: &str, output: &mut String) {
    for character in text.chars() {
        match character {
            '"' => output.push_str("\\\""),
            '\\' => output.push_str("\\\\"),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            '\u{08}' => output.push_str("\\b"),
            '\u{0C}' => output.push_str("\\f"),
            value if (value as u32) < 0x20 => {
                output.push_str(&format!("\\u{:04x}", value as u32));
            }
            value => output.push(value),
        }
    }
}

fn write_pretty(value: &Json, depth: usize, output: &mut String) {
    match value {
        Json::Null => output.push_str("null"),
        Json::Bool(true) => output.push_str("true"),
        Json::Bool(false) => output.push_str("false"),
        Json::Number(number) => output.push_str(number),
        Json::String(text) => {
            output.push('"');
            write_escaped(text, output);
            output.push('"');
        }
        Json::Array(values) => {
            if values.is_empty() {
                output.push_str("[]");
                return;
            }
            output.push_str("[\n");
            for (index, item) in values.iter().enumerate() {
                write_indent(depth + 1, output);
                write_pretty(item, depth + 1, output);
                if index + 1 < values.len() {
                    output.push(',');
                }
                output.push('\n');
            }
            write_indent(depth, output);
            output.push(']');
        }
        Json::Object(entries) => {
            if entries.is_empty() {
                output.push_str("{}");
                return;
            }
            output.push_str("{\n");
            for (index, (key, item)) in entries.iter().enumerate() {
                write_indent(depth + 1, output);
                output.push('"');
                write_escaped(key, output);
                output.push_str("\": ");
                write_pretty(item, depth + 1, output);
                if index + 1 < entries.len() {
                    output.push(',');
                }
                output.push('\n');
            }
            write_indent(depth, output);
            output.push('}');
        }
    }
}

struct Parser<'a> {
    bytes: &'a [u8],
    index: usize,
}

impl Parser<'_> {
    fn skip_whitespace(&mut self) {
        while matches!(
            self.bytes.get(self.index),
            Some(b' ' | b'\t' | b'\r' | b'\n')
        ) {
            self.index += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.index).copied()
    }

    fn parse_value(&mut self, depth: usize) -> Result<Json, String> {
        if depth > 128 {
            return Err("JSON nesting is too deep".to_string());
        }
        self.skip_whitespace();
        match self.peek() {
            Some(b'{') => self.parse_object(depth + 1),
            Some(b'[') => self.parse_array(depth + 1),
            Some(b'"') => Ok(Json::String(self.parse_string()?)),
            Some(b't') => {
                self.expect_literal(b"true")?;
                Ok(Json::Bool(true))
            }
            Some(b'f') => {
                self.expect_literal(b"false")?;
                Ok(Json::Bool(false))
            }
            Some(b'n') => {
                self.expect_literal(b"null")?;
                Ok(Json::Null)
            }
            Some(b'-' | b'0'..=b'9') => Ok(Json::Number(self.parse_number()?)),
            Some(byte) => Err(format!("unexpected JSON byte {} at {}", byte, self.index)),
            None => Err("unexpected end of JSON".to_string()),
        }
    }

    fn parse_object(&mut self, depth: usize) -> Result<Json, String> {
        self.index += 1;
        self.skip_whitespace();
        let mut entries = Vec::new();
        if self.peek() == Some(b'}') {
            self.index += 1;
            return Ok(Json::Object(entries));
        }
        loop {
            self.skip_whitespace();
            if self.peek() != Some(b'"') {
                return Err(format!("expected JSON object key at {}", self.index));
            }
            let key = self.parse_string()?;
            self.skip_whitespace();
            if self.peek() != Some(b':') {
                return Err(format!("expected ':' at {}", self.index));
            }
            self.index += 1;
            let value = self.parse_value(depth)?;
            entries.push((key, value));
            self.skip_whitespace();
            match self.peek() {
                Some(b',') => {
                    self.index += 1;
                }
                Some(b'}') => {
                    self.index += 1;
                    return Ok(Json::Object(entries));
                }
                Some(_) => return Err(format!("expected ',' or '}}' at {}", self.index)),
                None => return Err("unterminated JSON object".to_string()),
            }
        }
    }

    fn parse_array(&mut self, depth: usize) -> Result<Json, String> {
        self.index += 1;
        self.skip_whitespace();
        let mut values = Vec::new();
        if self.peek() == Some(b']') {
            self.index += 1;
            return Ok(Json::Array(values));
        }
        loop {
            let value = self.parse_value(depth)?;
            values.push(value);
            self.skip_whitespace();
            match self.peek() {
                Some(b',') => {
                    self.index += 1;
                }
                Some(b']') => {
                    self.index += 1;
                    return Ok(Json::Array(values));
                }
                Some(_) => return Err(format!("expected ',' or ']' at {}", self.index)),
                None => return Err("unterminated JSON array".to_string()),
            }
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        if self.peek() != Some(b'"') {
            return Err(format!("expected JSON string at {}", self.index));
        }
        self.index += 1;
        let mut output: Vec<u8> = Vec::new();
        while let Some(byte) = self.peek() {
            self.index += 1;
            match byte {
                b'"' => {
                    return String::from_utf8(output)
                        .map_err(|_| "JSON string is not valid UTF-8".to_string());
                }
                b'\\' => {
                    let Some(escaped) = self.peek() else {
                        return Err("unterminated JSON escape".to_string());
                    };
                    self.index += 1;
                    match escaped {
                        b'"' => output.push(b'"'),
                        b'\\' => output.push(b'\\'),
                        b'/' => output.push(b'/'),
                        b'b' => output.push(8),
                        b'f' => output.push(12),
                        b'n' => output.push(b'\n'),
                        b'r' => output.push(b'\r'),
                        b't' => output.push(b'\t'),
                        b'u' => {
                            if self.index + 4 > self.bytes.len() {
                                return Err("incomplete JSON unicode escape".to_string());
                            }
                            let hex = std::str::from_utf8(&self.bytes[self.index..self.index + 4])
                                .map_err(|_| "invalid JSON unicode escape".to_string())?;
                            let code = u32::from_str_radix(hex, 16)
                                .map_err(|_| "invalid JSON unicode escape".to_string())?;
                            self.index += 4;
                            let character = char::from_u32(code).unwrap_or('\u{FFFD}');
                            let mut buffer = [0u8; 4];
                            output.extend_from_slice(character.encode_utf8(&mut buffer).as_bytes());
                        }
                        _ => return Err(format!("invalid JSON escape at {}", self.index)),
                    }
                }
                value if value < 0x20 => {
                    return Err(format!(
                        "control character in JSON string at {}",
                        self.index
                    ));
                }
                value => output.push(value),
            }
        }
        Err("unterminated JSON string".to_string())
    }

    fn parse_number(&mut self) -> Result<String, String> {
        let start = self.index;
        if self.peek() == Some(b'-') {
            self.index += 1;
        }
        if matches!(self.peek(), Some(b'0'..=b'9')) {
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.index += 1;
            }
        } else {
            return Err(format!("invalid JSON number at {}", self.index));
        }
        if self.peek() == Some(b'.') {
            self.index += 1;
            if !matches!(self.peek(), Some(b'0'..=b'9')) {
                return Err(format!("invalid JSON number at {}", self.index));
            }
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.index += 1;
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.index += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.index += 1;
            }
            if !matches!(self.peek(), Some(b'0'..=b'9')) {
                return Err(format!("invalid JSON number at {}", self.index));
            }
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.index += 1;
            }
        }
        Ok(String::from_utf8_lossy(&self.bytes[start..self.index]).into_owned())
    }

    fn expect_literal(&mut self, expected: &[u8]) -> Result<(), String> {
        if self.bytes.len() < self.index + expected.len()
            || &self.bytes[self.index..self.index + expected.len()] != expected
        {
            return Err(format!("invalid JSON literal at {}", self.index));
        }
        self.index += expected.len();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_nested_values_and_escapes() {
        let value = parse(
            "{\"esearchresult\":{\"idlist\":[\"123\",\"456\"],\"count\":\"2\",\"querytranslation\":\"A\\\\B\\nC\"}}",
        )
        .unwrap();
        let result = value.get("esearchresult").unwrap();
        let ids: Vec<String> = result
            .get("idlist")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(Json::scalar_string)
            .collect();
        assert_eq!(ids, vec!["123", "456"]);
        assert_eq!(
            result.get("querytranslation").unwrap().as_str(),
            Some("A\\B\nC")
        );
    }

    #[test]
    fn rejects_truncated_json() {
        assert!(parse("{\"idlist\":[\"1\"").is_err());
        assert!(parse("{\"a\":1} trailing").is_err());
    }

    #[test]
    fn pretty_json_round_trips() {
        let value =
            parse("{\"a\":1,\"b\":[\"x\\n\",true],\"c\":{\"d\":\"q\\\\r\"},\"e\":null}").unwrap();
        let text = to_pretty(&value);
        assert_eq!(
            text,
            "{\n    \"a\": 1,\n    \"b\": [\n        \"x\\n\",\n        true\n    ],\n    \"c\": {\n        \"d\": \"q\\\\r\"\n    },\n    \"e\": null\n}"
        );
        assert_eq!(parse(&text).unwrap(), value);
    }
}
