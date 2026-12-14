use std::env;
use std::process::ExitCode;

unsafe extern "C" {
    fn run_gpu() -> i32;
}

fn main() -> ExitCode {
    assert_eq!(env::args().nth(1).as_deref(), Some("--gpu"));
    // the native entry point only schedules CUDA operations and copies their output
    ExitCode::from(unsafe { run_gpu() } as u8)
}
