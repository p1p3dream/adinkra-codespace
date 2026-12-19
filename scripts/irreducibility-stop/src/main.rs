// Project-local continuation gate. No subprocess, network, or compute launcher.
use serde_json::{Value as V, json};
use sha2::{Digest, Sha256};
use std::{
    env, fs,
    io::{self, Read},
    path::{Path, PathBuf},
    time::SystemTime,
};
const SCOPE: &str = "01a17f96-e21e-73d0-b57d-5c713fd31815";
fn safe(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 128
        && s.bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"-_".contains(&c))
}
fn err(s: &str) -> io::Error {
    io::Error::other(s)
}
fn note(v: &V, k: &str) -> bool {
    v[k].as_str().is_some_and(|x| x.trim().len() >= 10)
}
fn evidence(v: &V) -> bool {
    let Some(p) = v["path"].as_str() else {
        return false;
    };
    let p = Path::new(p);
    if !p.is_absolute()
        || !fs::metadata(p).is_ok_and(|m| m.is_file() && m.len() > 0 && m.len() <= 64 * 1024 * 1024)
    {
        return false;
    }
    let Ok(mut f) = fs::File::open(p) else {
        return false;
    };
    let mut h = Sha256::new();
    if io::copy(&mut f, &mut h).is_err() {
        return false;
    }
    Some(format!("{:x}", h.finalize()).as_str()) == v["sha256"].as_str()
}
fn cleared(dir: &Path, turn: &str) -> bool {
    let p = dir.join(format!("review-{turn}.json"));
    if !fs::metadata(&p)
        .and_then(|m| m.modified())
        .ok()
        .and_then(|t| SystemTime::now().duration_since(t).ok())
        .is_some_and(|age| age.as_secs() < 300)
    {
        return false;
    }
    let Some(v) = fs::read(&p)
        .ok()
        .and_then(|b| serde_json::from_slice::<V>(&b).ok())
    else {
        return false;
    };
    if v["turn_id"] != turn
        || v["session_id"] != SCOPE
        || v["scope"] != "standalone-117-irreducibility"
        || v["authorized_next_steps"]
            .as_array()
            .is_none_or(|a| !a.is_empty())
        || v["outstanding_handoffs"]
            .as_array()
            .is_none_or(|a| !a.is_empty())
        || !["worker_check", "queue_check", "reason"]
            .iter()
            .all(|k| note(&v, k))
        || !evidence(&v["evidence"])
    {
        return false;
    }
    match v["disposition"].as_str() {
        Some("decision") => {
            matches!(v["outcome"].as_str(), Some("irreducible" | "reducible"))
                && v["decision_target"] == "strict-11d-offshell-modulo-gauge"
                && v["scope_limited"] == false
                && [
                    "strict_charge_argument",
                    "gauge_argument",
                    "wave_argument",
                    "irreducibility_argument",
                    "alternative_routes_review",
                ]
                .iter()
                .all(|k| note(&v, k))
                && note(&v, "module_and_base")
                && evidence(&v["independent_audit"])
                && v["independent_audit"]["sha256"] != v["evidence"]["sha256"]
        }
        Some("external_blocker") => {
            note(&v, "recovery_condition")
                && note(&v, "alternatives_checked")
                && matches!(
                    v["blocking_kind"].as_str(),
                    Some(
                        "missing_external_input"
                            | "authorization_required"
                            | "unavailable_infrastructure"
                    )
                )
        }
        _ => false,
    }
}
fn handle(v: &V, dir: &Path) -> io::Result<V> {
    if v["session_id"] != SCOPE || v.get("agent_id").is_some_and(|x| !x.is_null()) {
        return Ok(json!({}));
    }
    let paused = dir.join("user-paused");
    if v["hook_event_name"] == "UserPromptSubmit" {
        let text = v["prompt"]
            .as_str()
            .unwrap_or("")
            .trim()
            .trim_end_matches(['.', '!'])
            .to_ascii_lowercase();
        match text.as_str() {
            "stop"
            | "pause"
            | "cancel"
            | "stop working"
            | "stop irreducibility"
            | "pause irreducibility"
            | "stop the investigation" => {
                fs::create_dir_all(dir)?;
                fs::write(paused, b"explicit user stop\n")?;
            }
            "resume" | "continue" | "resume irreducibility" | "continue irreducibility" => {
                match fs::remove_file(paused) {
                    Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
                    _ => (),
                }
            }
            _ => (),
        }
        return Ok(json!({}));
    }
    if v["hook_event_name"] != "Stop" || paused.try_exists()? {
        return Ok(json!({}));
    }
    let t = v["turn_id"].as_str().filter(|s| safe(s));
    if t.is_some_and(|id| cleared(dir, id)) {
        return Ok(json!({}));
    }
    let target = t
        .map(|s| dir.join(format!("review-{s}.json")))
        .unwrap_or_else(|| dir.join("MISSING-TURN-ID"));
    Ok(
        json!({"decision":"block","reason":format!("Continue toward strict 11D off-shell irreducibility modulo gauge. Check workers, queues and receipts. A scoped branch result, a control or a checkpoint is progress, not a decision of the target. Review supported alternatives before declaring no remaining work. Do not duplicate, interrupt, raise caps, rerun 1401 or launch unsupported physical probes. For a decision of the target or genuinely external blocker with no authorized work remaining, record a fresh evidenced review at {} per scripts/irreducibility-stop/README.md. Honor explicit user stops immediately.",target.display())}),
    )
}
fn run() -> io::Result<V> {
    let root = PathBuf::from(
        env::args_os()
            .nth(1)
            .ok_or_else(|| err("state dir missing"))?,
    );
    let mut b = vec![];
    io::stdin().take(16 * 1024 * 1024 + 1).read_to_end(&mut b)?;
    let v: V = serde_json::from_slice(&b)?;
    handle(&v, &root)
}
fn main() {
    match run() {
        Ok(v) => println!("{v}"),
        Err(_) => println!(
            "{}",
            json!({"decision":"block","reason":"Continuation gate input or state unavailable. Inspect the gate without launching or cancelling jobs."})
        ),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};
    static N: AtomicUsize = AtomicUsize::new(0);
    struct Tmp(PathBuf);
    impl Tmp {
        fn dir() -> Self {
            let d = env::temp_dir().join(format!(
                "stop-gate-{}-{}",
                std::process::id(),
                N.fetch_add(1, Ordering::SeqCst)
            ));
            fs::create_dir(&d).unwrap();
            Self(d)
        }
    }
    impl Drop for Tmp {
        fn drop(&mut self) {
            fs::remove_dir_all(&self.0).unwrap()
        }
    }
    fn event() -> V {
        json!({"hook_event_name":"Stop","session_id":SCOPE,"turn_id":"t1"})
    }
    fn blocked(e: &V, d: &Path) -> bool {
        handle(e, d).unwrap()["decision"] == "block"
    }
    fn ev(d: &Path, k: &str) -> V {
        let p = d.join(k);
        fs::write(&p, k).unwrap();
        json!({"path":p,"sha256":format!("{:x}",Sha256::digest(k.as_bytes()))})
    }
    fn review(d: &Path) -> V {
        json!({"session_id":SCOPE,"turn_id":"t1","scope":"standalone-117-irreducibility","authorized_next_steps":[],"outstanding_handoffs":[],"worker_check":"fixture: checked all workers","queue_check":"fixture: checked all queues","reason":"fixture: no available input","evidence":ev(d,"receipt"),"disposition":"external_blocker","blocking_kind":"missing_external_input","recovery_condition":"fixture: source file restored","alternatives_checked":"fixture: both archives unavailable"})
    }
    fn save(d: &Path, r: &V) {
        fs::write(d.join("review-t1.json"), serde_json::to_vec(r).unwrap()).unwrap()
    }
    #[test]
    fn handoff_and_repeat_block() {
        let d = Tmp::dir();
        let mut e = event();
        e["last_assistant_message"] = "rank 14; handed off".into();
        assert!(blocked(&e, &d.0));
        e["stop_hook_active"] = true.into();
        assert!(blocked(&e, &d.0));
    }
    #[test]
    fn coordinator_only() {
        let d = Tmp::dir();
        let mut e = event();
        e["session_id"] = "worker".into();
        assert!(!blocked(&e, &d.0));
        e = event();
        e["hook_event_name"] = "SubagentStop".into();
        assert!(!blocked(&e, &d.0));
    }
    #[test]
    fn stop_resume() {
        let d = Tmp::dir();
        let mut e = event();
        e["hook_event_name"] = "UserPromptSubmit".into();
        for (s, b) in [
            ("why are you stopping?", true),
            ("stop!", false),
            ("resume irreducibility", true),
        ] {
            e["prompt"] = s.into();
            handle(&e, &d.0).unwrap();
            assert_eq!(blocked(&event(), &d.0), b)
        }
    }
    #[test]
    fn external_blocker() {
        let d = Tmp::dir();
        let mut r = review(&d.0);
        save(&d.0, &r);
        assert!(!blocked(&event(), &d.0));
        for key in ["authorized_next_steps", "outstanding_handoffs"] {
            r[key] = json!(["one remaining"]);
            save(&d.0, &r);
            assert!(blocked(&event(), &d.0));
            r[key] = json!([])
        }
        r["blocking_kind"] = "milestone".into();
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
    }
    #[test]
    fn stale_or_changed() {
        let d = Tmp::dir();
        let r = review(&d.0);
        save(&d.0, &r);
        let p = d.0.join("review-t1.json");
        fs::File::options()
            .write(true)
            .open(p)
            .unwrap()
            .set_modified(SystemTime::UNIX_EPOCH)
            .unwrap();
        assert!(blocked(&event(), &d.0));
        save(&d.0, &r);
        fs::write(d.0.join("receipt"), "changed").unwrap();
        assert!(blocked(&event(), &d.0))
    }
    #[test]
    fn decision_binding() {
        let d = Tmp::dir();
        let mut r = review(&d.0);
        r["disposition"] = "decision".into();
        r["module_and_base"] = "fixture exact module and field".into();
        r["outcome"] = "rank14".into();
        r["independent_audit"] = ev(&d.0, "audit");
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
        r["outcome"] = "reducible".into();
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
        r["decision_target"] = "strict-11d-offshell-modulo-gauge".into();
        for field in [
            "strict_charge_argument",
            "gauge_argument",
            "wave_argument",
            "irreducibility_argument",
            "alternative_routes_review",
        ] {
            r[field] = "fixture argument only".into();
        }
        r["scope_limited"] = true.into();
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
        r["scope_limited"] = false.into();
        save(&d.0, &r);
        assert!(!blocked(&event(), &d.0));
        r["independent_audit"] = r["evidence"].clone();
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
    }
    #[test]
    fn wrong_review_or_turn() {
        let d = Tmp::dir();
        let mut r = review(&d.0);
        r["turn_id"] = "elsewhere".into();
        save(&d.0, &r);
        assert!(blocked(&event(), &d.0));
        let mut e = event();
        e["turn_id"] = "../review-t1".into();
        assert!(blocked(&e, &d.0));
    }
}
