use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Return the first non-empty executable override from the given variables.
pub(crate) fn configured_path(names: &[&str]) -> Option<PathBuf> {
    names.iter().find_map(|name| {
        std::env::var_os(name)
            .filter(|value| !value.is_empty())
            .map(PathBuf::from)
    })
}

/// Resolve the curl executable. An explicit environment override wins; on
/// Windows the native System32 copy is preferred over PATH so the portable
/// build uses the operating-system curl.
pub(crate) fn curl_executable(env_name: &str) -> OsString {
    if let Some(value) = std::env::var_os(env_name) {
        return value;
    }
    if let Some(path) = native_windows_curl() {
        return path.into_os_string();
    }
    OsString::from("curl")
}

fn native_windows_curl() -> Option<PathBuf> {
    if !cfg!(target_os = "windows") {
        return None;
    }
    let root = std::env::var_os("SystemRoot")?;
    let candidate = PathBuf::from(root).join("System32").join("curl.exe");
    candidate.is_file().then_some(candidate)
}

/// Look for a Windows executable (or an extensionless copy on other hosts)
/// beside another executable.
pub(crate) fn adjacent_program(directory: &Path, name: &str) -> Option<PathBuf> {
    let with_extension = format!("{name}.exe");
    let candidates = if cfg!(target_os = "windows") {
        [with_extension.as_str(), name]
    } else {
        [name, with_extension.as_str()]
    };
    candidates
        .into_iter()
        .map(|candidate| directory.join(candidate))
        .find(|candidate| candidate.is_file())
}

pub(crate) fn adjacent_to_executable(name: &str) -> Option<PathBuf> {
    std::env::current_exe()
        .ok()
        .and_then(|executable| executable.parent().map(Path::to_path_buf))
        .and_then(|directory| adjacent_program(&directory, name))
}

pub(crate) fn bundled_on_windows_among(names: &[&str]) -> Option<PathBuf> {
    if !cfg!(target_os = "windows") {
        return None;
    }
    let directory = std::env::current_exe().ok()?.parent()?.to_path_buf();
    names
        .iter()
        .find_map(|name| adjacent_program(&directory, name))
}

pub(crate) fn find_in_path(name: &str) -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    std::env::split_paths(&path).find_map(|directory| adjacent_program(&directory, name))
}

/// The Windows portable build keeps external programs beside `gntools.exe`.
pub(crate) fn bundled_on_windows(name: &str) -> Option<PathBuf> {
    if cfg!(target_os = "windows") {
        adjacent_to_executable(name)
    } else {
        None
    }
}

/// Build a command for an external tool without opening a console window on
/// Windows. The main executable is a GUI-subsystem binary, so console tools
/// launched from it would otherwise briefly flash a console.
pub(crate) fn command(program: &Path) -> Command {
    let command = Command::new(program);
    #[cfg(target_os = "windows")]
    let command = {
        use std::os::windows::process::CommandExt;
        let mut command = command;
        command.creation_flags(0x0800_0000);
        command
    };
    command
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn adjacent_program_respects_platform_executable_names() {
        let work =
            std::env::temp_dir().join(format!("gntools-rs-external-tools-{}", std::process::id()));
        let _ = fs::remove_dir_all(&work);
        fs::create_dir_all(&work).unwrap();
        assert_eq!(adjacent_program(&work, "tool"), None);
        fs::write(work.join("tool"), "plain").unwrap();
        assert_eq!(adjacent_program(&work, "tool"), Some(work.join("tool")));
        fs::write(work.join("tool.exe"), "windows").unwrap();
        let expected = if cfg!(target_os = "windows") {
            work.join("tool.exe")
        } else {
            work.join("tool")
        };
        assert_eq!(adjacent_program(&work, "tool"), Some(expected));
        let _ = fs::remove_dir_all(work);
    }
}
