// Full restriction on the four-coordinate Segre cone, not global interpolation.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs, process::Command};
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 5);
    let g = fs::read(&a[1]).unwrap();
    assert_eq!(
        sha(&g),
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
    );
    let p = [0usize, 7, 24, 31];
    let mut relation = vec![];
    for i in 0..11 {
        for (j, &a) in p.iter().enumerate() {
            for &b in &p[j..] {
                let q = |a: usize, b: usize| {
                    let k = 72 + 2 * (1024 * i + 32 * (31 - a) + b);
                    (if (a & 21).count_ones() % 2 == 0 {
                        2
                    } else {
                        -2
                    }) * i32::from(i16::from_le_bytes([g[k], g[k + 1]]))
                };
                let v = q(a, b) + if a == b { 0 } else { q(b, a) };
                if v != 0 {
                    relation.push((i, a, b, v));
                }
            }
        }
    }
    assert_eq!(relation, [(0, 0, 31, -4), (0, 7, 24, 4)]);
    let b = fs::read(&a[2]).unwrap();
    let h = sha(&b);
    assert_eq!(
        h,
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
    );
    let j = Command::new("gzip").args(["-dc", &a[2]]).output().unwrap();
    assert!(j.status.success());
    let j: Value = serde_json::from_slice(&j.stdout).unwrap();
    let en = j["entries"].as_array().unwrap();
    assert_eq!(en.len(), 216712);
    let mut id = vec![];
    let mut freq = [[0u64; 5]; 5];
    let mut edge = 0;
    let compact = |i: u64| 1 - 2 * ((i >> 2) & 1) as i64;
    for q in en {
        let r = q[1].as_u64().unwrap();
        let u = q[2].as_u64().unwrap();
        let right_twice = (0..8)
            .map(|z| (1 - 2 * ((u >> z) & 1) as i64) * compact(z))
            .sum::<i64>();
        assert_eq!(right_twice % 2, 0);
        let w = right_twice / 2
            + q[3]
                .as_array()
                .unwrap()
                .iter()
                .map(|i| compact(i.as_u64().unwrap()))
                .sum::<i64>();
        assert!(w.abs() <= 4 && w % 2 == 0);
        let s = ((4 + w) / 2) as usize;
        freq[r as usize][s] += 1;
        id.push((5 * r + s as u64) as u8);
        if r == 0 || r == 4 || s == 0 || s == 4 {
            edge += 1;
        }
    }
    let mut keys = BTreeSet::new();
    let mut basis = vec![];
    for r in 0..5usize {
        for s in 0..5usize {
            let n = r.min(s);
            let ex = [n, r - n, s - n, 4 + n - r - s];
            let k = ex
                .iter()
                .enumerate()
                .flat_map(|(i, k)| std::iter::repeat(p[i]).take(*k))
                .fold(0, |a, b| 32 * a + b);
            if r == 0 || r == 4 || s == 0 || s == 4 {
                keys.insert(k);
            }
            basis.push(json!({"id":5*r+s,"radical_degree":r,"positive_second_cartan_count":s,"face_normal_exponents_0_7_24_31":ex}));
        }
    }
    assert_eq!(keys.len(), 16);
    let red = fs::read_to_string(&a[3]).unwrap();
    let mut nrows = 0;
    for l in red.lines().skip(1) {
        for t in l.split_once('\t').unwrap().1.split_whitespace() {
            let k: usize = t.split_once(':').unwrap().0.parse().unwrap();
            assert!(!keys.contains(&k));
        }
        nrows += 1;
    }
    assert_eq!(nrows, 5742);
    fs::write(&a[4], &id).unwrap();
    println!(
        "{}",
        json!({"schema":"selected-seed-segre-face-weight-map-v1","seed_sha256":h,"reduction_sha256":sha(red.as_bytes()),"face_labels":p,"only_nonzero_restricted_quadric":relation,"degree_four_face_basis":basis,"entries_per_face_basis_by_r_then_s":freq,"archived_nonzero_entries_restricted":id.len(),"archived_values_that_identify_an_individual_ambient_standard_monomial_coefficient":edge,"map_sha256":sha(&id),"physical_evaluations":0,"scope":"exact restriction to the native four-coordinate Segre cone using bidegree and second compact Cartan; interior values are not individual ambient coefficients"})
    );
}
