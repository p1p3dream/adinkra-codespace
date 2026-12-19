use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
const P: i64 = 65521;
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn rd(p: &Path) -> (Value, String) {
    let x = fs::read(p).unwrap();
    (serde_json::from_slice(&x).unwrap(), h(&x))
}
fn fm(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    let mut n = P - 2;
    let mut r = 1;
    while n > 0 {
        if n & 1 == 1 {
            r = fm(r * a);
        }
        a = fm(a * a);
        n >>= 1;
    }
    r
}
fn rank<K: Copy + Ord>(a: impl Iterator<Item = BTreeMap<K, i64>>) -> usize {
    let mut basis = BTreeMap::<K, BTreeMap<K, i64>>::new();
    for mut v in a {
        while let Some((&k, &c)) = v.first_key_value() {
            if let Some(row) = basis.get(&k) {
                for (&j, &x) in row {
                    let y = fm(v.get(&j).copied().unwrap_or(0) - c * x);
                    if y == 0 {
                        v.remove(&j);
                    } else {
                        v.insert(j, y);
                    }
                }
            } else {
                let i = inv(c);
                v.values_mut().for_each(|x| *x = fm(*x * i));
                basis.insert(k, v);
                break;
            }
        }
    }
    basis.len()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        5,
        "NATIVE_DIR PRODUCTION_DIR SOURCE_REVIEW MARKED_ROOT_AUDIT"
    );
    let nd = Path::new(&a[1]);
    let pd = Path::new(&a[2]);
    let rev = Path::new(&a[3]);
    let (highest, hs) = rd(&rev.join("highest-audit.json"));
    let (word, ws) = rd(&rev.join("word-audit.json"));
    let (rt, rs) = rd(Path::new(&a[4]));
    assert_eq!(rt["checks"], 110);
    assert_eq!(highest["maps"], 20);
    assert_eq!(highest["raw_highest_row_dots_checked"], 217701);
    let mut proofs = vec![];
    for (g, n) in [(1, 2), (3, 5), (5, 6), (7, 7)] {
        let inrev = word["native"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["degree"] == g)
            .unwrap();
        let bytes = fs::read(nd.join(format!("j{g}-native.tsv"))).unwrap();
        assert_eq!(inrev["sha"], h(&bytes));
        let mut v = std::str::from_utf8(&bytes).unwrap().lines();
        assert_eq!(
            v.next().unwrap(),
            "map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue"
        );
        let mut src = BTreeMap::<String, BTreeMap<[i64; 5], i64>>::new();
        let mut eps = BTreeMap::new();
        for l in v {
            let (id, s) = l.split_once('\t').unwrap();
            let [e, m, a, b, s, x] = s
                .split('\t')
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert!(
                (0..65536).contains(&m)
                    && m.count_ones() == g
                    && 0 <= a
                    && a < b
                    && b <= 10
                    && (0..32).contains(&s)
                    && (1..P).contains(&x)
            );
            let geo = id.split('-').nth(1).unwrap();
            assert_eq!(
                match geo {
                    "g0" => 1,
                    "g1" => -1,
                    _ => panic!(),
                },
                e
            );
            assert_eq!(*eps.entry(id.to_string()).or_insert(e), e);
            assert!(
                src.entry(id.to_string())
                    .or_default()
                    .insert([e, m, a, b, s], x)
                    .is_none()
            );
        }
        assert_eq!(src.len(), n);
        let ids = src.keys().cloned().collect::<Vec<_>>();
        assert_eq!(inrev["map_ids"], json!(ids));
        let rank0 = rank(src.values().cloned());
        assert_eq!(rank0, n);
        let pp = pd.join(format!("j{g}"));
        let (prod, ps) = rd(&pp.join("matrix.json"));
        let tr = fs::read(pp.join("transport.tsv")).unwrap();
        assert_eq!(prod["transport_sha"], h(&tr));
        assert_eq!(prod["columns"], json!(ids));
        let mut v = std::str::from_utf8(&tr).unwrap().lines();
        assert_eq!(
            v.next().unwrap(),
            "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
        );
        let mut z = BTreeMap::<String, BTreeMap<[i64; 4], i64>>::new();
        for l in v {
            let (id, s) = l.split_once('\t').unwrap();
            let [e, m, w, d, x] = s
                .split('\t')
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert_eq!(e, eps[id]);
            assert!(
                (0..65536).contains(&m)
                    && m.count_ones() == g
                    && (0..256).contains(&w)
                    && (-1..9).contains(&d)
                    && (1..P).contains(&x)
            );
            assert!(
                z.entry(id.to_string())
                    .or_default()
                    .insert([e, m, w, d], x)
                    .is_none()
            );
        }
        assert!(z.keys().eq(ids.iter()));
        let rank1 = rank(z.values().cloned());
        assert_eq!(rank1, n);
        proofs.push(json!({"degree":g,"basis_ids":ids,"geometry_terms":src.values().map(|x|x.len()).sum::<usize>(),"transport_terms":z.values().map(|x|x.len()).sum::<usize>(),"geometry_sha":h(&bytes),"transport_sha":h(&tr),"matrix_sha":ps,"independent_geometry_rank":rank0,"independent_formal_transport_rank":rank1}));
    }
    println!(
        "{}",
        json!({"schema":"p05-1144-independent-source-admission-v1","highest_review_sha":hs,"marked_word_review_sha":ws,"actual_native_root_audit_sha":rs,"cases":proofs,"scope":"binds reviewed highest and marked native sources to signed ordered compact transport and formal rank; no physical evaluation"})
    );
}
