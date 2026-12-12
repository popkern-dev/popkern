#![warn(missing_docs)]

//! Structural lint helpers for popkern.
//!
//! Provides utilities used by structural tests (`tests/structural_*.rs`)
//! to enforce architectural rules. These are deterministic checks,
//! not LLM-based.

use std::fs;
use std::path::{Path, PathBuf};

/// Recursively find all `.rs` files under a directory.
pub fn find_rs_files(dir: &Path) -> Vec<PathBuf> {
    let mut files = Vec::new();
    if dir.is_dir()
        && let Ok(entries) = fs::read_dir(dir)
    {
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                files.extend(find_rs_files(&path));
            } else if path.extension().and_then(|e| e.to_str()) == Some("rs") {
                files.push(path);
            }
        }
    }
    files
}

/// Count the number of lines in a file.
pub fn line_count(path: &Path) -> usize {
    fs::read_to_string(path)
        .map(|s| s.lines().count())
        .unwrap_or(0)
}

/// Read a file's contents as a string.
pub fn read_file(path: &Path) -> String {
    fs::read_to_string(path).unwrap_or_default()
}

/// `text` with its test items removed: each `#[cfg(test)]` item (a
/// `mod tests;` declaration, an inline test module or a test-only
/// function) is blanked to empty lines, so line numbers hold and the
/// production code after it is still scanned. Stopping at the first
/// `#[cfg(test)]` line skipped every file whose test module is declared
/// at the top.
pub fn production_text(text: &str) -> String {
    let lines: Vec<&str> = text.lines().collect();
    let mut keep = vec![true; lines.len()];
    let mut k = 0;
    while k < lines.len() {
        if lines[k].trim() != "#[cfg(test)]" {
            k += 1;
            continue;
        }
        let start = k;
        // Past further attributes to the item.
        let mut j = k + 1;
        while j < lines.len() && lines[j].trim_start().starts_with("#[") {
            j += 1;
        }
        let mut depth: i64 = 0;
        let mut opened = false;
        let mut end = j;
        while end < lines.len() {
            for c in lines[end].chars() {
                match c {
                    '{' => {
                        depth += 1;
                        opened = true;
                    }
                    '}' => depth -= 1,
                    _ => {}
                }
            }
            let item_done = if opened {
                depth <= 0
            } else {
                lines[end].trim_end().ends_with(';')
            };
            if item_done {
                break;
            }
            end += 1;
        }
        for flag in keep.iter_mut().take((end + 1).min(lines.len())).skip(start) {
            *flag = false;
        }
        k = end + 1;
    }
    lines
        .iter()
        .zip(&keep)
        .map(|(l, &kept)| if kept { *l } else { "" })
        .collect::<Vec<_>>()
        .join("\n")
}
