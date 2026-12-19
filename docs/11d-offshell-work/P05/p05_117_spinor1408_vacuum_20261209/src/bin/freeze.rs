use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs,
    io::{BufWriter, Write},
    path::Path,
};
const P: i64 = 65521;
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(a: i64) -> i64 {
    let (mut x, mut y, mut n) = (a, 1, P - 2);
    while n > 0 {
        if n & 1 == 1 {
            y = md(y * x)
        }
        x = md(x * x);
        n /= 2
    }
    y
}
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
type K = (i8, u16, u8, i8);
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let root = Path::new(&a[1]);
    let wd = Path::new(&a[2]);
    let comb = fs::read(root.join("combined-40.json")).unwrap();
    assert_eq!(
        sha(&comb),
        "e82a167714d97bd0aae1278d549f26fc5f204893aeb9575c62cf4b467e72f34b"
    );
    let orig: Value = serde_json::from_slice(&comb).unwrap();
    let names: Vec<String> = serde_json::from_value(orig["columns"].clone()).unwrap();
    assert_eq!(names.len(), 40);
    let mut rows = BTreeMap::<Vec<u8>, Vec<Option<i64>>>::new();
    let mut files = BTreeMap::new();
    for l in fs::read_to_string(root.join("full-join-parents.tsv"))
        .unwrap()
        .lines()
    {
        let f: Vec<_> = l.split_whitespace().collect();
        let b = fs::read(root.join(f[1])).unwrap();
        assert_eq!(sha(&b), f[2]);
        let v: Value = serde_json::from_slice(&b).unwrap();
        let d = fs::read(root.join(f[3])).unwrap();
        assert_eq!(sha(&d), v["source_manifest_sha"]);
        let sm: Value = serde_json::from_slice(&d).unwrap();
        let h = sm["transport_sha"].as_str().unwrap();
        files.insert(f[0].to_string(), h.to_string());
        let mut cs = vec![0, 1];
        for id in v["appended_columns"].as_array().unwrap() {
            let s = format!("{}:{}:{}", f[0], h, id.as_str().unwrap());
            cs.push(names.iter().position(|v| v == &s).unwrap());
        }
        for (pos, v) in v["source_rows"]
            .as_array()
            .unwrap()
            .iter()
            .zip(v["matrix"].as_array().unwrap())
        {
            let pos: Vec<u8> = serde_json::from_value(pos.clone()).unwrap();
            let r = rows.entry(pos).or_insert_with(|| vec![None; 40]);
            for (&j, val) in cs.iter().zip(v.as_array().unwrap()) {
                let q = val.as_i64().unwrap();
                if let Some(x) = r[j].replace(q) {
                    assert_eq!(x, q);
                }
            }
        }
    }
    let raw = rows
        .values()
        .map(|r| r.iter().map(|x| x.unwrap()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    assert_eq!(raw.len(), 42);
    let mut x = raw.clone();
    let mut piv = vec![];
    for c in 0..40 {
        let i = piv.len();
        let Some(j) = (i..42).find(|&j| x[j][c] != 0) else {
            continue;
        };
        x.swap(i, j);
        let iv = inv(x[i][c]);
        for v in &mut x[i] {
            *v = md(*v * iv)
        }
        let row = x[i].clone();
        for j in 0..42 {
            if j != i {
                let z = x[j][c];
                for (k, &v) in row.iter().enumerate() {
                    x[j][k] = md(x[j][k] - v * z)
                }
            }
        }
        piv.push(c);
    }
    assert_eq!(piv.len(), 38);
    let free = (0..40).filter(|c| !piv.contains(c)).collect::<Vec<_>>();
    let mut ker = vec![];
    for c in &free {
        let mut v = vec![0; 40];
        v[*c] = 1;
        for (i, &j) in piv.iter().enumerate() {
            v[j] = md(-x[i][*c]);
        }
        assert!(
            raw.iter()
                .all(|r| md(r.iter().zip(&v).map(|(a, b)| a * b).sum()) == 0)
        );
        ker.push(v);
    }
    let mut all = [BTreeMap::<K, i64>::new(), BTreeMap::<K, i64>::new()];
    for k in 0..2 {
        for eps in [-1i8, 1] {
            all[k].insert((eps, 0, 128, -1), md(ker[k][0] + eps as i64 * ker[k][1]));
        }
    }
    for (grade, path) in a[3..].chunks_exact(2).map(|q| (&q[0], &q[1])) {
        let b = fs::read(path).unwrap();
        assert_eq!(sha(&b), files[grade]);
        let mut dict = BTreeMap::new();
        for l in std::str::from_utf8(&b).unwrap().lines().skip(1) {
            let f: Vec<_> = l.split_whitespace().collect();
            let j = *dict.entry(f[0]).or_insert_with(|| {
                names
                    .iter()
                    .position(|n| n == &format!("{}:{}:{}", grade, files[grade], f[0]))
                    .unwrap()
            });
            let key = (
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            );
            let coef: i64 = f[5].parse().unwrap();
            for k in 0..2 {
                if ker[k][j] != 0 {
                    let v = all[k].entry(key).or_default();
                    *v = md(*v + coef * ker[k][j]);
                }
            }
        }
    }
    let out = wd.join("frozen-two.tsv");
    let mut w = BufWriter::new(fs::File::create_new(&out).unwrap());
    writeln!(
        w,
        "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
    )
    .unwrap();
    for (k, z) in all.iter_mut().enumerate() {
        z.retain(|_, v| *v != 0);
        for (&(e, m, u, a), &v) in z.iter() {
            writeln!(w, "f{k}\t{e}\t{m}\t{u}\t{a}\t{v}").unwrap();
        }
    }
    w.flush().unwrap();
    println!(
        "{}",
        json!({"prime":P,"free_indices":free,"kernel":ker,"full_rows_checked":42,"columns":names,"template_sha":sha(&fs::read(out).unwrap()),"template_terms":all.each_ref().map(|m|m.len()),"scope":"two good-prime kernel coordinates on this fixed 42-row panel only"})
    );
}
