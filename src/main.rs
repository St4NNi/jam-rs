//! The jam binary: runs the command line and prints an error in one line.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use std::process::ExitCode;

#[cfg(not(target_env = "msvc"))]
#[global_allocator]
static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;

fn main() -> ExitCode {
    #[cfg(target_os = "linux")]
    if std::env::args_os()
        .nth(1)
        .is_some_and(|command| command == "index")
    {
        return_memory();
    }
    match jam_rs::run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("jam: {error}");
            ExitCode::FAILURE
        }
    }
}

/// Returns freed memory to the system after 200 ms rather than 10 s. Each stage of an index build
/// allocates anew, so its peak would hold what earlier ones freed; a search reuses its blocks.
#[cfg(target_os = "linux")]
fn return_memory() {
    use std::ffi::{c_char, c_int, c_void};
    unsafe extern "C" {
        #[link_name = "_rjem_mallctl"]
        fn mallctl(
            name: *const c_char,
            old: *mut c_void,
            old_length: *mut usize,
            new: *mut c_void,
            new_length: usize,
        ) -> c_int;
    }
    // The arena of this thread, and the default of those that other threads open.
    for name in [c"arena.0.dirty_decay_ms", c"arenas.dirty_decay_ms"] {
        let mut milliseconds: isize = 200;
        let (value, none) = ((&raw mut milliseconds).cast(), std::ptr::null_mut());
        // SAFETY: both names take one `ssize_t`, which jemalloc only reads. On failure the
        // default stays, which needs no more than memory.
        unsafe {
            mallctl(
                name.as_ptr(),
                none,
                std::ptr::null_mut(),
                value,
                size_of::<isize>(),
            )
        };
    }
}
