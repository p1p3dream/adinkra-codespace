use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
const P: i64 = 65521;
const MET: [i64; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, 4];
type Z = BTreeMap<(u16, u16, Vec<usize>), i64>;
fn act(a: u16, i: usize, j: usize) -> Option<(u16, i64)> {
    let (i, j, sg) = if a & (1 << i) != 0 && a & (1 << j) == 0 {
        (i, j, 1)
    } else if a & (1 << j) != 0 && a & (1 << i) == 0 {
        (j, i, -1)
    } else {
        return None;
    };
    let b = a ^ (1 << i);
    let grade = (a & ((1 << i) - 1)).count_ones() + (b & ((1 << j) - 1)).count_ones();
    Some((
        b | (1 << j),
        sg * MET[i] * if grade % 2 == 0 { 1 } else { -1 },
    ))
}
fn start(b: &[u16]) -> Z {
    let mut z = Z::new();
    for i in 0..9 {
        for j in i + 1..9 {
            for &a in b {
                if let Some((bb, t)) = act(a, i, j) {
                    *z.entry(((1 << 9) | (1 << i) | (1 << j), bb, vec![]))
                        .or_default() += t / (MET[i] * MET[j]);
                }
            }
        }
    }
    z.retain(|_, v| *v != 0);
    z
}
// Each application stores four times the true rational result relative to the incoming scale.
fn cross(z: &Z, shift: i64) -> Z {
    let mut y = Z::new();
    for ((a, b, w), &v) in z {
        *y.entry((*a, *b, w.clone())).or_default() += 4 * shift * v;
        for i in 0..9 {
            for j in i + 1..10 {
                if let Some((aa, t)) = act(*a, i, j) {
                    let m = -8 * t * v / (MET[i] * MET[j]);
                    if j == 9 {
                        let mut w2 = vec![i];
                        w2.extend(w.iter());
                        *y.entry((aa, *b, w2)).or_default() += m;
                    } else {
                        if let Some((bb, t2)) = act(*b, i, j) {
                            *y.entry((aa, bb, w.clone())).or_default() += t2 * m;
                        }
                        for (k, &l) in w.iter().enumerate() {
                            if l == i || l == j {
                                let mut w2 = w.clone();
                                w2[k] = if l == i { j } else { i };
                                *y.entry((aa, *b, w2)).or_default() +=
                                    m * if l == i { MET[i] } else { -MET[j] };
                            }
                        }
                    }
                }
            }
        }
    }
    y.retain(|_, v| *v != 0);
    y
}
fn read(p: &Path) -> (Value, String) {
    let b = fs::read(p).unwrap();
    (
        serde_json::from_slice(&b).unwrap(),
        format!("{:x}", Sha256::digest(b)),
    )
}
fn check(z: &Z, den: i64, rows: &Value) -> usize {
    let r: Vec<(u16, u16, Vec<usize>, i64)> = serde_json::from_value(rows.clone()).unwrap();
    let mut m = z.clone();
    for (a, b, w, x) in &r {
        assert_eq!(
            m.remove(&(*a, *b, w.clone())).unwrap().rem_euclid(P),
            (x * den).rem_euclid(P)
        );
    }
    assert!(m.values().all(|x| x % P == 0));
    r.len()
}
include!("../c35_outer.inc");
fn main() {
    let a: Vec<_> = env::args().collect();
    let (tab, table_sha) = read(Path::new(&a[1]));
    assert_eq!(
        table_sha,
        "3ab323218b0989e4973b5ce57ef92d57630b332a57758afcfcc5fa91ddb991e1"
    );
    let mut u = vec![];
    for i in [1, 2] {
        for j in [3, 4] {
            for k in [5, 6] {
                u.push((1 << i) | (1 << j) | (1 << k));
            }
        }
    }
    let z = start(&u);
    let y = cross(&z, 8);
    let t = cross(&y, 24);
    let mut stages = vec![];
    for (idx, (stage, den)) in [(&z, 1), (&y, 4), (&t, 3072)].into_iter().enumerate() {
        let (v, s) = read(&Path::new(&a[2]).join(format!("stage{idx}.json")));
        stages.push(json!([idx, den, check(stage, den, &v["entries"]), s]));
    }
    let mut n = 0;
    for b in 0u16..512 {
        if b.count_ones() == 3 {
            let z = cross(&cross(&start(&[b]), 8), 24);
            n += check(&z, 3072, &tab["compact"][b.to_string()]);
        }
    }
    assert_eq!(n, 58968);
    println!(
        "{}",
        json!({"scope":"exact signed exterior (W+24)(W+8)/192 C35 highest plus direct exact formula on all 84 compact wedge inputs; no seed, no Schur or pole evaluation","outer_and_frame_check":outer(&tab,&u),"metric":MET,"table_sha":table_sha,"stages_index_common_denominator_nonzero_coeffs_sha":stages,"compact_columns":84,"all_compact_reduced_coefficients":n})
    );
}
