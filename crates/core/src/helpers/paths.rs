//! The names of local files as Java prints them.
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use std::path::{Path, PathBuf};

/// `File.getAbsolutePath()` for a message. Java has the working directory from its start. If
/// there is none here, the path stays relative.
pub(crate) fn absolute_path(file: &Path) -> PathBuf {
    IOUtil::absolutePath(file).unwrap_or_else(|_| IOUtil::filePath(file))
}

pub(crate) fn display_uri(file: &Path) -> String {
    super::hts_fingerprint::path_uri(file).unwrap_or_else(|_| file.display().to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_absolute_path_keeps_dots_and_loses_separators() {
        let here = std::env::current_dir().unwrap();
        let here = here.to_str().unwrap();
        for (file, expected) in [
            ("a", format!("{here}/a")),
            ("./a//../b/", format!("{here}/./a/../b")),
            ("", here.to_owned()),
            (".", format!("{here}/.")),
            ("//a/b//", "/a/b".to_owned()),
            ("/", "/".to_owned()),
        ] {
            assert_eq!(absolute_path(file.as_ref()).to_str(), Some(&*expected));
        }
    }
}
