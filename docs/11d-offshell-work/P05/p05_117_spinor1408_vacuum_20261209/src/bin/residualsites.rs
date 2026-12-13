use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs};
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    let raw = fs::read(&a[1]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&raw)),
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1"
    );
    let d: Value = serde_json::from_slice(&raw).unwrap();
    let old = fs::read(&a[2]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&old)),
        "87fea959a10b84ee7462b66440b7cf49c3b4f18ec7cd7c5faf20390dd4eb39ec"
    );
    let mut old = std::str::from_utf8(&old)
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|s| s.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(old.len(), 18);
    let b = fs::read(&a[3]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&b)),
        "34c67e0af2406848b2751b17ca7166a2e6deb44ffa446e79a619aef3ff92aed5"
    );
    for l in std::str::from_utf8(&b).unwrap().lines() {
        old.insert(l.split_whitespace().map(|v| v.parse().unwrap()).collect());
    }
    assert_eq!(old.len(), 42);
    let g = &d["gate"];
    let at = |j: usize, i: usize, k: usize| g[j][i][k].as_i64().unwrap();
    let mut new = BTreeSet::new();
    for r in [1, 3] {
        let ok: BTreeSet<Vec<i64>> = serde_json::from_value(d["weights"][r].clone()).unwrap();
        let mut keys = vec![];
        for t in 0usize..256 {
            for u in 0usize..256 {
                if (t.count_ones() + u.count_ones()) % 2 == 0 || old.contains(&vec![r, t, u]) {
                    continue;
                }
                let w = (0..4)
                    .map(|i| (at(0, i, 128) - at(1, i, t) - at(2, i, u)).rem_euclid(65521))
                    .collect::<Vec<_>>();
                if ok.contains(&w) {
                    keys.push((t, u));
                }
            }
        }
        let n = 4;
        assert!(keys.len() >= n);
        for j in 0..n {
            let (t, u) = keys[(2 * j + 1) * keys.len() / (2 * n)];
            assert!(new.insert((r, t, u)));
            println!("{r} {t} {u}")
        }
    }
    assert_eq!(new.len(), 8);
}
