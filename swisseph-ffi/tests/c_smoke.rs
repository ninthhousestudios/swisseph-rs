use std::path::{Path, PathBuf};
use std::process::Command;

#[test]
fn c_smoke_test() {
    let crate_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let c_src = crate_dir.join("tests/c/smoke.c");
    let include_dir = crate_dir.join("include");

    let lib_dir = built_lib_dir();
    let exe_path = lib_dir.join("c_smoke_test");

    let cc = std::env::var("CC").unwrap_or_else(|_| "cc".into());

    let mut compile_cmd = Command::new(&cc);
    compile_cmd
        .arg(&c_src)
        .arg(format!("-I{}", include_dir.display()))
        .arg(format!("-L{}", lib_dir.display()))
        .arg("-lswisseph_ffi")
        .arg("-lm")
        .arg("-lpthread");
    if cfg!(target_os = "linux") {
        compile_cmd.arg("-ldl");
    }
    compile_cmd.arg("-o").arg(&exe_path);

    let compile = compile_cmd.output();

    let compile = match compile {
        Ok(o) => o,
        Err(e) => {
            eprintln!("Skipping C smoke test: C compiler `{cc}` not available: {e}");
            return;
        }
    };

    if !compile.status.success() {
        let stderr = String::from_utf8_lossy(&compile.stderr);
        let stdout = String::from_utf8_lossy(&compile.stdout);
        panic!(
            "C compilation failed (exit {}):\nstdout: {stdout}\nstderr: {stderr}",
            compile.status
        );
    }

    let mut run_cmd = Command::new(&exe_path);
    run_cmd.env(
        "LD_LIBRARY_PATH",
        format!(
            "{}:{}",
            lib_dir.display(),
            std::env::var("LD_LIBRARY_PATH").unwrap_or_default()
        ),
    );
    if cfg!(target_os = "macos") {
        run_cmd.env(
            "DYLD_LIBRARY_PATH",
            format!(
                "{}:{}",
                lib_dir.display(),
                std::env::var("DYLD_LIBRARY_PATH").unwrap_or_default()
            ),
        );
    }

    let run = run_cmd.output().expect("failed to run C smoke test binary");
    let stdout = String::from_utf8_lossy(&run.stdout);
    let stderr = String::from_utf8_lossy(&run.stderr);
    println!("{stdout}");
    if !stderr.is_empty() {
        eprintln!("{stderr}");
    }
    assert!(
        run.status.success(),
        "C smoke test exited with {}",
        run.status
    );
}

/// Build the `swisseph-ffi` library and return the directory cargo placed it in.
///
/// `cargo test` builds the cdylib/staticlib under its build-dir
/// (`target/<profile>/build/swisseph-ffi/<hash>/out/` with cargo's new layout) and does not
/// uplift them to `target/<profile>/`. Only `cargo build` does that. Rather than guessing either
/// layout, run `cargo build` and read the artifact paths from its JSON messages. That also
/// guarantees the C program links against the library built from the current source, not
/// a stale one left in `target/<profile>/` by an earlier build.
fn built_lib_dir() -> PathBuf {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let mut cmd = Command::new(cargo);
    cmd.args([
        "build",
        "-p",
        "swisseph-ffi",
        "--lib",
        "--message-format=json-render-diagnostics",
    ])
    .current_dir(env!("CARGO_MANIFEST_DIR"));
    if !cfg!(debug_assertions) {
        cmd.arg("--release");
    }
    let out = cmd
        .output()
        .expect("invariant: cargo is runnable from a cargo test");
    assert!(
        out.status.success(),
        "cargo build -p swisseph-ffi failed:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );

    let stdout = String::from_utf8_lossy(&out.stdout);
    let lib_name = format!(
        "{}swisseph_ffi{}",
        std::env::consts::DLL_PREFIX,
        std::env::consts::DLL_SUFFIX
    );
    stdout
        .lines()
        .filter_map(|line| serde_json::from_str::<serde_json::Value>(line).ok())
        .filter(|msg| {
            msg["reason"] == "compiler-artifact" && msg["target"]["name"] == "swisseph_ffi"
        })
        .filter_map(|msg| msg["filenames"].as_array().cloned())
        .flatten()
        .filter_map(|f| f.as_str().map(PathBuf::from))
        .find(|p| p.file_name().is_some_and(|n| n == lib_name.as_str()))
        .and_then(|p| p.parent().map(Path::to_path_buf))
        .unwrap_or_else(|| panic!("cargo build reported no {lib_name} artifact:\n{stdout}"))
}
