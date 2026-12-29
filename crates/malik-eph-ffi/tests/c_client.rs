//! Compile and run a real consumer of the public header and dynamic library.
//! Uses clang on MSVC and cc elsewhere (override with CC).
#[path = "../../malik-eph/tests/support/mod.rs"]
mod support;

use std::{env, fs, path::Path, process::Command};

#[test]
fn c_client() {
    // cargo test does not guarantee a top-level cdylib. Request that artifact
    // explicitly, without relying on Cargo's hashed internal directory layout.
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let target = env::var_os("CARGO_TARGET_DIR")
        .map(Into::into)
        .unwrap_or_else(|| root.join("../../target"));
    assert!(Command::new(env!("CARGO"))
        .args(["build", "--offline", "--lib", "--target-dir"])
        .arg(&target)
        .status()
        .unwrap()
        .success());
    let dir = target.join("debug").canonicalize().unwrap();
    let name = format!("malik-client-{}", std::process::id());
    let exe = dir.join(format!("{name}{}", env::consts::EXE_SUFFIX));
    let pack = format!("{name}.meph");
    let cc = env::var_os("CC").unwrap_or_else(|| {
        if cfg!(target_env = "msvc") {
            "clang"
        } else {
            "cc"
        }
        .into()
    });
    let mut compiler = Command::new(cc);
    compiler
        .args([
            "-std=c11",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-pedantic",
            "-D_CRT_SECURE_NO_WARNINGS",
            "-Iinclude",
            "tests/client.c",
            "-o",
        ])
        .arg(&exe);
    if cfg!(target_env = "msvc") {
        compiler.arg(dir.join("malik_eph_ffi.dll.lib"));
    } else {
        compiler.arg("-L").arg(&dir).arg("-lmalik_eph_ffi");
        if !cfg!(windows) {
            compiler.arg("-lm");
        }
    }
    assert!(compiler
        .status()
        .expect("a native C11 compiler is required")
        .success());
    fs::write(dir.join(&pack), support::sky()).unwrap();
    let result = Command::new(&exe)
        .current_dir(&dir)
        .env("LD_LIBRARY_PATH", &dir)
        .env("DYLD_LIBRARY_PATH", &dir)
        .arg(&pack)
        .status();
    fs::remove_file(dir.join(pack)).unwrap();
    fs::remove_file(exe).unwrap();
    assert!(result.unwrap().success());
}
