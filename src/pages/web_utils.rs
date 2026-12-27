use std::ffi::OsString;
use std::fs;
use std::path::Path;
use std::process::Command;

fn curl_executable(env_name: &str) -> OsString {
    std::env::var_os(env_name).unwrap_or_else(|| OsString::from("curl"))
}

struct CurlRequest<'a> {
    timeout_secs: u64,
    user_agent: &'a str,
    headers: &'a [(&'a str, &'a str)],
    range: Option<(u64, u64)>,
    curl_env: &'a str,
}

fn build_command(url: &str, request: &CurlRequest<'_>, output: Option<&Path>) -> Command {
    let mut command = Command::new(curl_executable(request.curl_env));
    command
        .arg("--silent")
        .arg("--show-error")
        .arg("--location")
        .arg("--fail")
        .arg("--max-time")
        .arg(request.timeout_secs.to_string())
        .arg("--user-agent")
        .arg(request.user_agent);
    if let Some((start, end)) = request.range {
        command.arg("--range").arg(format!("{start}-{end}"));
    }
    for (name, value) in request.headers {
        command.arg("-H").arg(format!("{name}: {value}"));
    }
    if let Some(output) = output {
        command.arg("--output").arg(output);
    }
    command.arg(url);
    command
}

fn curl_error(output: &std::process::Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr);
    let message = stderr.trim();
    if message.is_empty() {
        format!("curl exited with status {}", output.status)
    } else {
        message.to_string()
    }
}

pub(crate) fn http_get_bytes(
    url: &str,
    timeout_secs: u64,
    user_agent: &str,
    headers: &[(&str, &str)],
    range: Option<(u64, u64)>,
    curl_env: &str,
) -> Result<Vec<u8>, String> {
    let request = CurlRequest {
        timeout_secs,
        user_agent,
        headers,
        range,
        curl_env,
    };
    let output = build_command(url, &request, None)
        .output()
        .map_err(|error| format!("could not run curl: {error}"))?;
    if !output.status.success() {
        return Err(curl_error(&output));
    }
    Ok(output.stdout)
}

pub(crate) fn http_get_text(
    url: &str,
    timeout_secs: u64,
    user_agent: &str,
    headers: &[(&str, &str)],
    range: Option<(u64, u64)>,
    curl_env: &str,
) -> Result<String, String> {
    let bytes = http_get_bytes(url, timeout_secs, user_agent, headers, range, curl_env)?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

pub(crate) fn http_download(
    url: &str,
    destination: &Path,
    timeout_secs: u64,
    user_agent: &str,
    curl_env: &str,
) -> Result<(), String> {
    if let Some(parent) = destination.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    let request = CurlRequest {
        timeout_secs,
        user_agent,
        headers: &[],
        range: None,
        curl_env,
    };
    let output = build_command(url, &request, Some(destination))
        .output()
        .map_err(|error| format!("could not run curl: {error}"))?;
    if !output.status.success() {
        let _ = fs::remove_file(destination);
        return Err(curl_error(&output));
    }
    Ok(())
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-web-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn uses_the_configured_curl_and_returns_text_and_downloads() {
        let work = temp_dir("curl");
        let curl = work.join("fake-curl.sh");
        fs::write(
            &curl,
            "#!/bin/sh\nout=''\nwhile [ $# -gt 0 ]; do\n  case \"$1\" in\n    --output) out=\"$2\"; shift 2;;\n    *) shift;;\n  esac\ndone\nif [ -n \"$out\" ]; then printf 'hello web' > \"$out\"; else printf 'hello web'; fi\n",
        )
        .unwrap();
        let mut permissions = fs::metadata(&curl).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&curl, permissions).unwrap();
        let env_name = format!(
            "GNTOOLS_TEST_WEB_CURL_{}",
            NEXT_ID.fetch_add(1, Ordering::Relaxed)
        );
        unsafe {
            std::env::set_var(&env_name, &curl);
        }
        assert_eq!(
            http_get_text("https://example.invalid", 5, "test", &[], None, &env_name).unwrap(),
            "hello web"
        );
        let destination = work.join("download.txt");
        http_download(
            "https://example.invalid",
            &destination,
            5,
            "test",
            &env_name,
        )
        .unwrap();
        assert_eq!(fs::read_to_string(destination).unwrap(), "hello web");
        unsafe {
            std::env::remove_var(&env_name);
        }
        let _ = fs::remove_dir_all(work);
    }
}
