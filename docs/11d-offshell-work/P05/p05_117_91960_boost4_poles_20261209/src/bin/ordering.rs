use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as M, BTreeSet as S},
    env, fs,
    io::{BufRead, BufReader},
};
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let c = fs::read(&a[1]).unwrap();
    assert_eq!(
        h(&c),
        "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e"
    );
    let cb: Value = serde_json::from_slice(&c).unwrap();
    let one = cb["single_creator"]["one_creator_columns"]
        .as_array()
        .unwrap();
    let mut x = M::new();
    for r in one {
        assert_eq!(r[1].as_array().unwrap().len(), 1);
        x.insert(
            r[0].as_u64().unwrap(),
            r[1][0][0].as_u64().unwrap() as usize,
        );
    }
    let y: Vec<_> = x.values().copied().collect();
    assert_eq!(
        y.iter().copied().collect::<S<_>>(),
        (0..16).collect::<S<_>>()
    );
    let mut cases = 0;
    for m in 0..=65535usize {
        if ![1,3,5,7].contains(&m.count_ones()) {
            continue;
        }
        let ids: Vec<_> = (0..16).filter(|&i| m >> i & 1 == 1).map(|i| y[i]).collect();
        let n = ids
            .iter()
            .enumerate()
            .flat_map(|(i, &v)| ids[i + 1..].iter().map(move |&a| usize::from(v > a)))
            .sum::<usize>();
        let (mut p, mut out) = (0, 0usize);
        for &j in &ids {
            p += (out >> (j + 1)).count_ones() as usize;
            assert_eq!(out >> j & 1, 0);
            out |= 1 << j;
        }
        assert_eq!(n % 2, p % 2);
        assert_eq!(out.count_ones(), m.count_ones());
        cases += 1;
    }
    let mut out = vec![];
    for (j, expected) in [(1,2),(3,8),(5,16),(7,24)] {
        let path = format!("{}/j{j}/transport.tsv", a[2]);
        let mut f = BufReader::new(fs::File::open(&path).unwrap());
        let mut sha = Sha256::new();
        let mut line = String::new();
        f.read_line(&mut line).unwrap();
        assert_eq!(
            line.trim_end(),
            "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
        );
        sha.update(line.as_bytes());
        let r: Value =
            serde_json::from_slice(&fs::read(format!("{}/native/j{j}-native.json", a[2])).unwrap())
                .unwrap();
        let expected_ids: M<_, _> = r["maps"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|u|u["terms"].as_u64().unwrap()!=0)
            .map(|u| {
                (
                    u["map_id"].as_str().unwrap().to_owned(),
                    u["epsilon"].as_i64().unwrap(),
                )
            })
            .collect();
        assert_eq!(r["maps"].as_array().unwrap().len(),expected);
        let mut last = None;
        let mut ids = S::new();
        let mut count = 0;
        loop {
            line.clear();
            if f.read_line(&mut line).unwrap() == 0 {
                break;
            }
            sha.update(line.as_bytes());
            let e: Vec<_> = line.trim_end().split('\t').collect();
            assert_eq!(e.len(), 6);
            let t: Vec<i64> = e[1..].iter().map(|a| a.parse().unwrap()).collect();
            assert_eq!(t[0], expected_ids[e[0]]);
            assert!((0..65536).contains(&t[1]));
            assert_eq!(t[1].count_ones(), j);
            assert!((0..256).contains(&t[2]));
            assert!((-1..=8).contains(&t[3]));
            assert!((1..65521).contains(&t[4]));
            let k = (e[0].to_owned(), t[0], t[1], t[2], t[3]);
            assert!(last.as_ref().is_none_or(|p| p < &k));
            last = Some(k);
            ids.insert(e[0].to_owned());
            count += 1;
        }
        assert_eq!(ids, expected_ids.keys().cloned().collect());
        let x = format!("{:x}", sha.finalize());
        let v: Value =
            serde_json::from_slice(&fs::read(format!("{}/j{j}/inverse.json", a[2])).unwrap())
                .unwrap();
        assert_eq!(v["results"][0]["production_transport_sha"], x);
        out.push(json!({"degree":j,"maps":expected,"structural_zero_maps":expected-expected_ids.len(),"rows":count,"sha":x}));
    }
    println!(
        "{}",
        json!({"schema":"p05-91960-boost4-native-transport-order-audit-v1","creator_permutation_sign_checks":cases,"grades":out,"physical_reads":0})
    );
}
