use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
};
fn h(p: &Path) -> String {
    format!("{:x}", Sha256::digest(fs::read(p).unwrap()))
}
fn check(p: &Path, s: &str) {
    assert_eq!(h(p), s, "authentication: {}", p.display())
}
fn read(p: &Path) -> Value {
    serde_json::from_slice(&fs::read(p).unwrap()).unwrap()
}
fn run(c: &mut Command, p: &Path) {
    let tmp = p.with_extension("inflight");
    let f = fs::File::create_new(&tmp).unwrap();
    let status = c.stdout(Stdio::from(f)).status().unwrap();
    assert!(
        status.success(),
        "child failed: {status}, see {}",
        tmp.display()
    );
    assert!(!p.exists());
    fs::rename(tmp, p).unwrap();
}
fn panel(n: usize, t: &Value) {
    let s = |k: &str| t[k].as_str().unwrap();
    let a = Path::new(s("artifacts"));
    let w = Path::new(s("work"));
    let i = Path::new(s("source"));
    let bin = Path::new(s("bin"));
    let family = s("family");
    let p = w.join(format!("{family}-{n}-once"));
    let ledger = p.join("complete.json");
    let src = i.join(format!("leaves{n}.json"));
    let sr = s(if n == 18 {
        "leaves18_sha"
    } else {
        "leaves24_sha"
    });
    check(&src, sr);
    let witness = read(&src);
    assert_eq!(witness["seed_reads"], 0);
    assert_eq!(witness["transport_sha"], t["template_sha"]);
    let expected = t["columns"].as_u64().unwrap() as usize;
    assert_eq!(witness["results"].as_array().unwrap().len(), n * expected);
    let auth = format!("{:x}", Sha256::digest(t.to_string().as_bytes()));
    if p.exists() {
        assert!(
            ledger.is_file(),
            "already owned or interrupted, inspect {} without restarting",
            p.display()
        );
        let d = read(&ledger);
        assert_eq!(d["authorization"], auth);
        check(
            &a.join(format!("{family}-{n}-audit.json")),
            d["audit_sha"].as_str().unwrap(),
        );
        return;
    }
    fs::create_dir(&p).unwrap();
    fs::write(p.join("authorization.json"), t.to_string()).unwrap();
    let mut c = Command::new(bin.join("framebatch"));
    let base = if n == 18 {
        "batch.json"
    } else {
        "next-sites.tsv"
    };
    if n == 24 {
        c.env("P05_VERIFIED_VACUUM24", a.join("next24-j2-audit.json"));
    }
    c.arg(s("tables"))
        .arg(s("seed"))
        .arg(s("old_transport"))
        .arg(a.join(base))
        .arg(i.join("transport.tsv"))
        .arg(s("template_sha"))
        .arg(expected.to_string())
        .arg(p.join("residuals"));
    let prod = p.join("production.json");
    run(&mut c, &prod);
    let mut d = Command::new(bin.join("frameaudit"));
    let verified = p.join("audit.json");
    d.arg(i.join(format!("leaves{n}")))
        .arg(s("seed"))
        .arg(s("tables"))
        .arg(&src)
        .arg(sr)
        .arg(&prod);
    run(&mut d, &verified);
    for (f, key) in [(&prod, "batch"), (&verified, "audit"), (&src, "stencils")] {
        let dest = a.join(format!("{family}-{n}-{key}.json"));
        assert!(!dest.exists());
        fs::copy(f, &dest).unwrap();
        assert_eq!(h(f), h(&dest));
    }
    fs::write(&ledger,json!({"authorization":auth,"audit_sha":h(&verified),"production_sha":h(&prod),"source_sha":sr}).to_string()).unwrap();
}
fn main() {
    let t: Value = read(&PathBuf::from(
        std::env::args().nth(1).expect("signed input ticket path"),
    ));
    let s = |k: &str| t[k].as_str().unwrap();
    assert!(matches!(
        (s("family"), t["columns"].as_i64().unwrap()),
        ("fullj6", 12) | ("fullj8", 5)
    ));
    assert_eq!(t["qualification"].as_array().unwrap().len() >= 2, true);
    for pair in t["qualification"].as_array().unwrap() {
        check(
            Path::new(pair[0].as_str().unwrap()),
            pair[1].as_str().unwrap(),
        );
    }
    check(
        &Path::new(s("source")).join("transport.tsv"),
        s("template_sha"),
    );
    thread::scope(|scope| {
        scope.spawn(|| panel(18, &t));
        scope.spawn(|| panel(24, &t));
    });
    println!(
        "both disjoint panels audited and admitted for {}",
        s("family")
    );
}
