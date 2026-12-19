use serde_json::json;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, fs};
type Key = [i64; 5];
const P: i64 = 65521;
fn inv(mut x: i64) -> i64 {
    let (mut n, mut z) = (P - 2, 1);
    while n != 0 {
        if n & 1 == 1 {
            z = z * x % P
        }
        x = x * x % P;
        n >>= 1;
    }
    z
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    let expected = [
        (
            1,
            4,
            "f12d8ed44cbfb0fd8fbd7457fd2504dac0f084a1e93b8a8532812d1b2aeb9199",
        ),
        (
            3,
            12,
            "9b107b112380cb5b562313bf1a1c84b40e401c9e916b2e6641be97b54703c673",
        ),
        (
            5,
            16,
            "a2d916c23c83d7e5e375a2c5944778c2a1dd45e7405bb3b599c5cac2aa4d2b89",
        ),
        (
            7,
            14,
            "d12eb4232ebb0519fbb2d92726375f3cb03a015831dce132f2db542c4eea9ab1",
        ),
    ];
    let mut run = vec![];
    for (j, k, sha) in expected {
        let bytes = fs::read(format!("{}/j{j}-native.tsv", a[1])).unwrap();
        assert_eq!(format!("{:x}", Sha256::digest(&bytes)), sha);
        let lines = std::str::from_utf8(&bytes).unwrap();
        let mut columns = Map::<&str, Map<Key, i64>>::new();
        for l in lines.lines().skip(1) {
            let (id, rest) = l.split_once('\t').unwrap();
            let [eps, m, a, b, s, x]: [i64; 6] = rest
                .split('\t')
                .map(|q| q.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert!(x > 0 && x < P && m.count_ones() == j);
            assert!(
                columns
                    .entry(id)
                    .or_default()
                    .insert([eps, m, a, b, s], x)
                    .is_none()
            );
        }
        assert_eq!(columns.len(), k);
        let mut basis = Map::<Key, Map<Key, i64>>::new();
        let mut pivot = vec![];
        for (id, mut c) in columns {
            let mut accepted = false;
            while let Some((&a, &x)) = c.first_key_value() {
                if let Some(b) = basis.get(&a) {
                    for (&k, &q) in b {
                        let y = (c.get(&k).copied().unwrap_or(0) - x * q).rem_euclid(P);
                        if y != 0 {
                            c.insert(k, y);
                        } else {
                            c.remove(&k);
                        }
                    }
                } else {
                    let i = inv(x);
                    for q in c.values_mut() {
                        *q = *q * i % P;
                    }
                    basis.insert(a, c);
                    accepted = true;
                    pivot.push(json!([id, a, x]));
                    break;
                }
            }
            assert!(accepted, "dependent {id}");
        }
        run.push(json!({"creator_degree":j,"native_geometry_rank":basis.len(),"pivot_order":pivot,"sha":sha}));
    }
    println!(
        "{}",
        json!({"prime":P,"sparse_marked_geometry":run,"scope":"native geometry independence only, not a physical rank","physical_reads":0})
    );
}
