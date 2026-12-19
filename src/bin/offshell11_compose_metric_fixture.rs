#[path = "../offshell11/mod.rs"]
mod offshell11;

use sha2::{Digest, Sha256};
use std::fs;

const BF_SHA256: &str = "8ceba47303ebfbad89c4bb8ff657a45f9cf1febec63fdb3b617c1d4fac47f1d7";
const FB_SHA256: &str = "704e23341482630d715cd39eb47d6c6b8e2f16c9b7cd7fa5e77ebc255b2e4a42";

fn boxed<E: std::fmt::Debug>(error: E) -> Box<dyn std::error::Error> {
    format!("{error:?}").into()
}

fn run(bf_path: &str, fb_path: &str) -> Result<(), Box<dyn std::error::Error>> {
    let bf_bytes = fs::read(bf_path)?;
    let fb_bytes = fs::read(fb_path)?;
    if format!("{:x}", Sha256::digest(&bf_bytes)) != BF_SHA256
        || format!("{:x}", Sha256::digest(&fb_bytes)) != FB_SHA256
    {
        return Err("bounded input fixture hash mismatch".into());
    }
    let (bf, bf_summary) =
        offshell11::stream::read_map_bounded(&mut bf_bytes.as_slice(), 121).map_err(boxed)?;
    let (fb, fb_summary) =
        offshell11::stream::read_map_bounded(&mut fb_bytes.as_slice(), 110).map_err(boxed)?;
    if bf_summary.degree_shift != 0 || fb_summary.degree_shift != 1 {
        return Err("bounded fixture grading mismatch".into());
    }
    let result = bf
        .compose(&fb, "internal_bf_after_fb_metric_alpha0_p0_v1")
        .map_err(boxed)?;
    offshell11::stream::write_map(&mut std::io::stdout().lock(), &result)?;
    Ok(())
}

fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 2 {
        eprintln!("usage: offshell11_compose_metric_fixture BF_STREAM FB_STREAM");
        std::process::exit(2);
    }
    if let Err(error) = run(&args[0], &args[1]) {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
