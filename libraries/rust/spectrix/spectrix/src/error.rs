use std::fmt;
use std::path::Path;

#[derive(Debug)]
pub enum Error {
    Io(String),
    Format(String),
    Input(String),
    Unsupported(String),
}

pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    pub(crate) fn io(path: &Path, e: std::io::Error) -> Self {
        Error::Io(format!("{}: {e}", path.display()))
    }

    pub(crate) fn format(path: &Path, msg: &str) -> Self {
        Error::Format(format!("{}: {msg}", path.display()))
    }

    pub(crate) fn input(msg: impl Into<String>) -> Self {
        Error::Input(msg.into())
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(m) => write!(f, "i/o error: {m}"),
            Error::Format(m) => write!(f, "data format error: {m}"),
            Error::Input(m) => write!(f, "invalid input: {m}"),
            Error::Unsupported(m) => write!(f, "unsupported: {m}"),
        }
    }
}

impl std::error::Error for Error {}
