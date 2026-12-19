use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::Path,
};
const P: i64 = 65521;
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn r(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut x: i64) -> i64 {
    assert_ne!(x, 0);
    let (mut y, mut e) = (1, P - 2);
    while e > 0 {
        if e & 1 == 1 {
            y = r(x * y);
        }
        x = r(x * x);
        e >>= 1;
    }
    y
}
fn rank(a: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>) {
    assert!(!a.is_empty() && a.iter().all(|x| x.len() == 20));
    let mut q = a.to_vec();
    let mut ri: Vec<_> = (0..q.len()).collect();
    let mut cols = vec![];
    for col in 0..20 {
        let k = cols.len();
        let Some(i) = (k..ri.len()).rev().find(|&i| q[i][col] != 0) else {
            continue;
        };
        q.swap(i, k);
        ri.swap(i, k);
        let p = inv(q[k][col]);
        let w = q[k].clone();
        for row in q.iter_mut().skip(k + 1) {
            let f = r(row[col] * p);
            for j in col..20 {
                row[j] = r(row[j] - f * w[j]);
            }
        }
        cols.push(col);
    }
    ri.truncate(cols.len());
    ri.sort_unstable();
    (ri, cols)
}
// Division-free row expansion by subset. Expansion sign is crossings with already chosen columns.
fn det(a: &[Vec<i64>]) -> i64 {
    let n = a.len();
    assert!(n <= 20 && a.iter().all(|x| x.len() == n));
    let mut dp = vec![0i64; 1 << n];
    dp[0] = 1;
    for m in 1usize..dp.len() {
        let row = m.count_ones() as usize - 1;
        let mut d = 0;
        let mut ch = m;
        while ch != 0 {
            let j = ch.trailing_zeros() as usize;
            let x = 1 << j;
            ch ^= x;
            d += a[row][j]
                * dp[m ^ x]
                * if (m >> (j + 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
        }
        dp[m] = r(d);
    }
    dp[dp.len() - 1]
}
fn audit(a: &[Vec<i64>]) -> Value {
    let (ri, ci) = rank(a);
    let minor: Vec<Vec<_>> = ri
        .iter()
        .map(|&i| ci.iter().map(|&j| a[i][j]).collect())
        .collect();
    let d = det(&minor);
    assert_ne!(d, 0);
    if minor.len() > 1 {
        let mut x = minor.clone();
        x.swap(0, 1);
        assert_eq!(det(&x), r(-d));
    }
    json!({"rows":ri,"columns":ci,"rank":minor.len(),"division_free_determinant":d})
}
fn nn(x: &Value) -> i64 {
    x.as_i64().unwrap()
}
fn load(p: &Path, sha: &str) -> Vec<u8> {
    assert_eq!(sha.len(), 64);
    let x = fs::read(p).unwrap();
    assert_eq!(h(&x), sha, "binding {}", p.display());
    x
}
fn get<'a>(x: &'a Value, k: &str) -> &'a str {
    x[k].as_str().unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    if a.get(1).is_some_and(|x| x == "--self-test") {
        let mut x: Vec<Vec<_>> = (0..20)
            .map(|i| {
                (0..20)
                    .map(|j| {
                        if i == j {
                            i as i64 + 1
                        } else if j > i {
                            (i + 3 * j) as i64
                        } else {
                            0
                        }
                    })
                    .collect()
            })
            .collect();
        let d = (1..=20).fold(1, |a, b| r(a * b));
        assert_eq!(audit(&x)["division_free_determinant"], d);
        x[10] = x[11].clone();
        assert_eq!(audit(&x)["rank"], 19);
        assert_eq!(det(&[vec![1, 2], vec![3, 4]]), P - 2);
        println!(
            "{}",
            json!({"synthetic_only":true,"triangular_det":d,"duplicate_rank":19})
        );
        return;
    }
    assert_eq!(a.len(), 3, "AUDIT_ENVELOPE ENVELOPE_SHA");
    let base = Path::new(&a[1]).parent().unwrap();
    let vr = load(Path::new(&a[1]), &a[2]);
    let v: Value = serde_json::from_slice(&vr).unwrap();
    assert_eq!(v["schema"], "p05-1144-independent-matrix-envelope-v1");
    assert_eq!(v["prime"], P);
    assert_eq!(v["c"], 41224);
    // Pin six role-specific artifacts. The envelope SHA must be supplied by this independent audit owner.
    let needed = [
        "normalized_tt44",
        "character",
        "frame",
        "actual_action_audit",
        "physical_run",
        "physical_replay",
    ];
    let mut ef = BTreeMap::new();
    for k in needed {
        let z = &v["evidence"][k];
        let b = load(&base.join(get(z, "path")), get(z, "sha"));
        assert!(!b.is_empty());
        ef.insert(k, h(&b));
    }
    assert_eq!(
        ef["normalized_tt44"],
        "a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d"
    );
    assert_eq!(ef.values().collect::<BTreeSet<_>>().len(), needed.len());
    let cols = v["columns"].as_array().unwrap();
    assert_eq!(cols.len(), 20);
    let mut ids = BTreeSet::new();
    let mut caps = BTreeMap::new();
    let mut eps = BTreeMap::new();
    for x in cols {
        let id = get(x, "id");
        assert!(!id.is_empty() && ids.insert(id));
        let g = nn(&x["geometry"]);
        let j = nn(&x["j"]);
        let e = nn(&x["center_epsilon"]);
        assert!([0, 1].contains(&g) && [1, 3, 5, 7].contains(&j) && [-1, 1].contains(&e));
        assert_eq!(*eps.entry(g).or_insert(e), e);
        *caps.entry((g, j)).or_insert(0) += 1;
    }
    assert_eq!(eps[&0], -eps[&1]);
    assert_eq!(
        caps,
        BTreeMap::from([
            ((0, 1), 1),
            ((0, 3), 2),
            ((0, 5), 3),
            ((0, 7), 3),
            ((1, 1), 1),
            ((1, 3), 3),
            ((1, 5), 3),
            ((1, 7), 4)
        ])
    );
    let mut sites = BTreeSet::new();
    let mut spectra = BTreeMap::new();
    let mat: Vec<Vec<i64>> = v["rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| {
            let [gr, t, u, m]: [u16; 4] = serde_json::from_value(z["raw"].clone()).unwrap();
            assert!(gr <= 4 && t < 256 && u < 256);
            let d = i64::from(gr) + 16 - i64::from(m.count_ones());
            assert!([1, 3].contains(&d) && nn(&z["d"]) == d);
            assert!(sites.insert([gr, t, u, m]));
            *spectra.entry(d).or_insert(0) += 1;
            let b: Vec<i64> = serde_json::from_value(z["values"].clone()).unwrap();
            assert_eq!(b.len(), 20);
            assert!(b.iter().all(|x| (0..P).contains(x)));
            b
        })
        .collect();
    let ans = audit(&mat);
    println!(
        "{}",
        json!({"schema":"p05-1144-independent-rank-v1","scope":"finite-field arithmetic on admitted envelope; source and physical proofs require independent admission","envelope_sha":h(&vr),"evidence_shas":ef,"rows_by_d":spectra,"audit":ans})
    );
}
