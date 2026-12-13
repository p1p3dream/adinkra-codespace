use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs};
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let b = fs::read(&a[1]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&b)),
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1"
    );
    let table: Value = serde_json::from_slice(&b).unwrap();
    let g = &table["gate"];
    let f = |k: usize, i: usize, v: usize| g[k][i][v].as_i64().unwrap();
    assert_eq!(
        (0..4).map(|i| f(0, i, 0)).collect::<Vec<_>>(),
        vec![2, 0, 0, 0]
    );
    let mut emitted = BTreeSet::new();
    assert!(a.len() >= 5);
    let held: BTreeSet<[usize; 4]> = a[4..]
        .iter()
        .flat_map(|p| {
            fs::read_to_string(p)
                .unwrap()
                .lines()
                .map(|l| {
                    l.split_whitespace()
                        .map(|s| s.parse().unwrap())
                        .collect::<Vec<_>>()
                        .try_into()
                        .unwrap()
                })
                .collect::<Vec<_>>()
        })
        .collect();
    for r in [0, 2] {
        let weights: BTreeSet<[i64; 4]> =
            serde_json::from_value(table["weights"][r].clone()).unwrap();
        let mut choices = vec![];
        for u in 0usize..256 {
            for t in 0usize..256 {
                let wt = std::array::from_fn(|i| {
                    ([0i64, 1, 1, 0][i] - f(1, i, t) - f(2, i, u)).rem_euclid(65521)
                });
                if (t.count_ones() + u.count_ones()) % 2 == 0 && weights.contains(&wt) {
                    if !held.contains(&[r, t, u, 65535]) {
                        choices.push((t, u));
                    }
                }
            }
        }
        let n: usize = a[2].parse().unwrap();
        let offset: usize = a[3].parse().unwrap();
        eprintln!("r {r} admissible {}", choices.len());
        let n = n.min(choices.len());
        assert!(offset <= 1);
        for j in 0..n {
            let (t, u) = choices[(4 * j + 1 + 2 * offset) * choices.len() / (4 * n)];
            assert!(emitted.insert((r, t, u)));
            println!("{r}\t{t}\t{u}\t65535");
        }
    }
}
