mod raw {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_input_20261209/check.rs");
    use serde_json::{Value, json};
    use sha2::{Digest, Sha256};
    const P: i64 = 65521;
    const C: i64 = 41224;
    type VV = BTreeMap<[usize; 4], i64>;
    fn fm(x: i64) -> i64 {
        x.rem_euclid(P)
    }
    fn pow(mut a: i64, mut n: i64) -> i64 {
        let mut q = 1;
        while n != 0 {
            if n & 1 == 1 {
                q = fm(q * a);
            }
            a = fm(a * a);
            n >>= 1;
        }
        q
    }
    fn put<K: Ord + Copy>(x: &mut BTreeMap<K, i64>, k: K, v: i64) {
        let q = fm(v + x.get(&k).copied().unwrap_or(0));
        if q == 0 {
            x.remove(&k);
        } else {
            x.insert(k, q);
        }
    }
    fn h(a: &[u8]) -> String {
        format!("{:x}", Sha256::digest(a))
    }
    fn dotp(a: usize) -> i64 {
        match a {
            1 => -2,
            6 => 1,
            _ => 0,
        }
    }
    pub fn audit() {
        let arg: Vec<_> = std::env::args().collect();
        let bin = fs::read(&arg[1]).unwrap();
        assert_eq!(
            h(&bin),
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
        );
        let g: [M; 11] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    i32::from(i16::from_le_bytes([bin[p], bin[p + 1]]))
                        * if (1..=5).contains(&a) { 2 } else { 1 }
                })
            })
        });
        let mut piv = BTreeMap::<[usize; 4], VV>::new();
        let mut summary = vec![];
        let mut files = vec![];
        for (path, kind, expected) in [(&arg[2], 560, 3), (&arg[3], 144, 2)] {
            let bytes = fs::read(path).unwrap();
            let document: Value = serde_json::from_slice(&bytes).unwrap();
            let number = |x: &Value| x.as_u64().unwrap() as usize;
            assert_eq!(number(&document["source_kind"]), kind);
            let rows = document["unit_minor"].as_array().unwrap();
            let unk = number(&document["matrix_cols"]);
            let eqs = number(&document["matrix_rows"]);
            assert_eq!(rows.len() + expected, unk);
            let rr: std::collections::BTreeSet<_> = rows.iter().map(|r| number(&r[0])).collect();
            let cc: std::collections::BTreeSet<_> = rows.iter().map(|r| number(&r[1])).collect();
            assert_eq!(rr.len(), rows.len());
            assert_eq!(cc.len(), rows.len());
            assert!(*rr.last().unwrap() < eqs && *cc.last().unwrap() < unk);
            let det = rows.iter().fold(1, |q, r| {
                let v = number(&r[2]) as i64;
                assert!((1..P).contains(&v));
                fm(q * v)
            });
            assert_eq!(
                det,
                document["pivot_order_minor_determinant"].as_i64().unwrap()
            );
            files.push(json!({"kind":kind,"sha":h(&bytes),"unit_minor_determinant":det,"input_matrix_sha":document["matrix_sha_le_u32_row_column_residue"],"rank":rows.len(),"columns":unk,"rows":eqs}));
            let maps = document["maps"].as_array().unwrap();
            assert_eq!(maps.len(), expected);
            for m in maps {
                assert_eq!(number(&m["epsilon"]), 1);
                let mut z = VV::new();
                let mut tr = BTreeMap::new();
                let mut ip = BTreeMap::new();
                let mut ch = VV::new();
                let mut masks = std::collections::BTreeSet::new();
                for row in m["entries"].as_array().unwrap() {
                    let v: Vec<usize> = serde_json::from_value(row[0].clone()).unwrap();
                    assert_eq!(v.len(), 4);
                    let [k, a, b, s]: [usize; 4] = v.try_into().unwrap();
                    let w = row[1].as_i64().unwrap();
                    assert_eq!(k.count_ones(), 8);
                    assert!(k < 65536 && a < b && b < 11 && s < 32 && (1..P).contains(&w));
                    assert!(z.insert([k, a, b, s], w).is_none());
                    masks.insert(k);
                    for (j, c) in col(&g[a], s) {
                        put(&mut tr, (k, b, j), w * i64::from(c));
                    }
                    for (j, c) in col(&g[b], s) {
                        put(&mut tr, (k, a, j), -w * i64::from(c));
                    }
                    put(&mut ip, (k, b, s), w * dotp(a));
                    put(&mut ip, (k, a, s), -w * dotp(b));
                    for (j, c) in col(&g[1], s) {
                        put(&mut ch, [k, a, b, j], w * i64::from(c));
                    }
                    for (j, c) in col(&g[6], s) {
                        put(&mut ch, [k, a, b, j], -2 * w * i64::from(c));
                    }
                    put(&mut ch, [k, a, b, s], -2 * C * w);
                }
                assert!(
                    tr.is_empty() && ip.is_empty() && ch.is_empty(),
                    "native projection {}",
                    m["map_id"]
                );
                let nz = z.len();
                loop {
                    let (&k, &v) = z.first_key_value().expect("dependent native v*");
                    if let Some(r) = piv.get(&k) {
                        for (&j, &x) in r {
                            put(&mut z, j, -v * x);
                        }
                    } else {
                        let q = pow(v, P - 2);
                        for v in z.values_mut() {
                            *v = fm(*v * q);
                        }
                        piv.insert(k, z);
                        summary.push(json!({"map":m["map_id"],"native_nonzero":nz,"masks":masks.len(),"native_joint_unit_pivot":k,"native_pivot_factor":v}));
                        break;
                    }
                }
            }
        }
        assert_eq!(piv.len(), 5);
        println!(
            "{}",
            json!({"schema":"p05-j8-g0-native-five-unit-rank-v1","prime":P,"files":files,"native_rank":piv.len(),"checks":"all native terms: gamma trace, momentum contraction, chirality and wedge degree; joint complete vstar rank","maps":summary})
        );
    }
}
fn main() {
    raw::audit();
}
