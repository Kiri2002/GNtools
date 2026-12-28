// Console output helpers that do not panic when stdout/stderr is unavailable,
// as is the case for a Windows GUI-subsystem executable launched by clicking.

use std::fmt;

pub(crate) fn stdout(arguments: fmt::Arguments<'_>) {
    use std::io::Write;
    let _ = writeln!(std::io::stdout(), "{arguments}");
}

pub(crate) fn stderr(arguments: fmt::Arguments<'_>) {
    use std::io::Write;
    let _ = writeln!(std::io::stderr(), "{arguments}");
}
