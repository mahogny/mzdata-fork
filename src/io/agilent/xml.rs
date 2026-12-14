//! A minimal element tree over `quick-xml`, enough for the small XML side
//! files of an Agilent `.d` directory.
use std::io;

use quick_xml::events::Event;
use quick_xml::Reader;

#[derive(Debug, Default, Clone)]
pub(crate) struct Element {
    /// Local name, without namespace prefix
    pub name: String,
    pub attrs: Vec<(String, String)>,
    pub children: Vec<Element>,
    pub text: String,
}

impl Element {
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }

    pub fn child(&self, name: &str) -> Option<&Element> {
        self.children.iter().find(|c| c.name == name)
    }

    pub fn children_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a Element> + 'a {
        self.children.iter().filter(move |c| c.name == name)
    }

    pub fn child_text(&self, name: &str) -> Option<&str> {
        self.child(name).map(|c| c.text.trim())
    }

    /// All elements named `name` below this one, in document order.
    pub fn descendants<'a>(&'a self, name: &str, out: &mut Vec<&'a Element>) {
        for c in &self.children {
            if c.name == name {
                out.push(c);
            }
            c.descendants(name, out);
        }
    }
}

fn local(name: &[u8]) -> String {
    let s = String::from_utf8_lossy(name);
    match s.rsplit_once(':') {
        Some((_, l)) => l.to_string(),
        None => s.into_owned(),
    }
}

fn start(e: &quick_xml::events::BytesStart) -> Element {
    let mut el = Element { name: local(e.name().as_ref()), ..Default::default() };
    for attr in e.attributes().flatten() {
        el.attrs.push((local(attr.key.as_ref()), String::from_utf8_lossy(&attr.value).into_owned()));
    }
    el
}

/// Parse a whole document and return its root element.
pub(crate) fn parse(bytes: &[u8]) -> io::Result<Element> {
    let bytes = bytes.strip_prefix(b"\xEF\xBB\xBF").unwrap_or(bytes);
    let mut reader = Reader::from_reader(bytes);
    let mut stack: Vec<Element> = vec![Element::default()];
    let mut buf = Vec::new();
    let err = |e: quick_xml::Error| io::Error::new(io::ErrorKind::InvalidData, e.to_string());
    loop {
        match reader.read_event_into(&mut buf).map_err(err)? {
            Event::Start(e) => stack.push(start(&e)),
            Event::Empty(e) => {
                let el = start(&e);
                stack.last_mut().unwrap().children.push(el);
            }
            Event::End(_) => {
                if stack.len() < 2 {
                    return Err(io::Error::new(io::ErrorKind::InvalidData, "unbalanced XML end tag"));
                }
                let el = stack.pop().unwrap();
                stack.last_mut().unwrap().children.push(el);
            }
            Event::Text(t) => {
                let s = t.decode().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?;
                stack.last_mut().unwrap().text.push_str(&s);
            }
            Event::CData(t) => {
                stack.last_mut().unwrap().text.push_str(&String::from_utf8_lossy(&t));
            }
            Event::Eof => break,
            _ => {}
        }
        buf.clear();
    }
    let mut doc = stack.pop().unwrap();
    if !stack.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "unclosed XML element"));
    }
    doc.children
        .pop()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty XML document"))
}

pub(crate) fn parse_file(path: &std::path::Path) -> io::Result<Element> {
    parse(&std::fs::read(path)?)
}
