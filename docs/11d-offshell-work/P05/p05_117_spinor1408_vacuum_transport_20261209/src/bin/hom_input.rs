use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs};
const P: i64 = 65521;
#[derive(Deserialize)]
struct Packet {
    maps: Vec<HMap>,
}
#[derive(Deserialize)]
struct HMap {
    map_id: String,
    #[serde(alias = "quartets", alias = "sextets", alias = "octets")]
    pairs: Vec<Pair>,
}
#[derive(Deserialize)]
struct Pair {
    #[serde(alias = "quartet_mask", alias = "sextet_mask", alias = "octet_mask")]
    pair_mask: u16,
    epsilon: i32,
    entries: Vec<(u8, u8, u8, String, String, String)>,
}
fn residue(s: &str) -> i64 {
    let (negative, t) = if let Some(s) = s.strip_prefix('-') {
        (true, s)
    } else {
        (false, s)
    };
    assert!(!t.is_empty() && t.bytes().all(|x| x.is_ascii_digit()));
    let v = t.bytes().fold(0, |r, b| (10 * r + i64::from(b - b'0')) % P);
    if negative { (-v).rem_euclid(P) } else { v }
}
fn inverse(mut a: i64) -> i64 {
    assert!(a != 0, "denominator divisible by prime");
    let (mut z, mut n) = (1, P - 2);
    while n != 0 {
        if n & 1 == 1 {
            z = z * a % P
        }
        a = a * a % P;
        n >>= 1;
    }
    z
}
fn modular_template(path: &str, grade: u32, sha: &str) {
    let raw = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&raw)), sha);
    let raw = std::str::from_utf8(&raw).unwrap();
    let sealed_header = raw.lines().next().unwrap();
    let marked = sealed_header
        == "source_map_id\tsource_chirality\tgeometric_chirality\tcompact_dim\tcreator_mask\ta\tb\tspin\tcoefficient_mod_65521";
    assert!(
        marked
            || sealed_header
                == "chirality\tcompact_dim\tcreator_mask\ta\tb\tspin\tcoefficient_mod_65521"
    );
    if grade == 6 {
        assert!(
            marked,
            "j6 source and geometry chirality must remain distinct"
        );
    }
    println!("map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue");
    let mut seen = BTreeSet::new();
    let mut count = [0; 4];
    for line in raw.lines().skip(1) {
        let (map, source, row) = if marked {
            let (name, tail) = line.split_once('\t').unwrap();
            let (src, tail) = tail.split_once('\t').unwrap();
            assert!(
                !name.is_empty()
                    && name
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
            );
            (Some(name), Some(src.parse::<i64>().unwrap()), tail)
        } else {
            (None, None, line)
        };
        let data: Vec<i64> = row.split('\t').map(|n| n.parse().unwrap()).collect();
        let [e, dim, m, a, b, s, c]: [i64; 7] = data.try_into().unwrap();
        assert!(
            [-1, 1].contains(&e)
                && [128, 432].contains(&dim)
                && (0..65536).contains(&m)
                && m.count_ones() == grade
        );
        if let Some(source) = source {
            assert_eq!(e, if grade % 4 == 2 { -source } else { source });
        }
        assert!(0 <= a && a < b && b < 11 && (0..32).contains(&s) && (1..P).contains(&c));
        assert!(seen.insert((map, e, dim, m, a, b, s)));
        count[2 * usize::from(e > 0) + usize::from(dim == 432)] += 1;
        let id = if e > 0 { "plus" } else { "minus" };
        if let Some(name) = map {
            println!("{name}\t{e}\t{m}\t{a}\t{b}\t{s}\t{c}");
        } else {
            println!("j{grade}-{id}\t{e}\t{m}\t{a}\t{b}\t{s}\t{c}");
        }
    }
    if grade == 4 {
        assert_eq!(count, [12802, 8624, 12842, 8612]);
    } else {
        assert!(count[0] + count[1] > 0 && count[2] + count[3] > 0);
    }
}
fn higher_json(path: &str, grade: u32, sha: &str) {
    let b = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha);
    let v: serde_json::Value = serde_json::from_slice(&b).unwrap();
    let maps = v["maps"].as_array().unwrap();
    assert_eq!(maps.len(), if grade == 6 { 12 } else { 5 });
    let mut names = BTreeSet::new();
    let mut rows = BTreeSet::new();
    println!("map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue");
    for m in maps {
        let id = m["map_id"].as_str().unwrap();
        assert!(
            !id.is_empty()
                && id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                && names.insert(id)
        );
        let mut emit = |e: i32, k: u16, a: u8, b: u8, s: u8, x: i64| {
            assert!(
                [-1, 1].contains(&e)
                    && k.count_ones() == grade
                    && a < b
                    && b < 11
                    && s < 32
                    && (0..P).contains(&x)
            );
            assert!(rows.insert((id, e, k, a, b, s)));
            println!("{id}\t{e}\t{k}\t{a}\t{b}\t{s}\t{x}");
        };
        if let Some(entries) = m["entries"].as_array() {
            assert_eq!(v["prime"], P);
            let e: i32 = serde_json::from_value(m["epsilon"].clone()).unwrap();
            assert!(!entries.is_empty());
            for entry in entries {
                let (k, a, b, s, x) = if entry.as_array().unwrap().len() == 2 {
                    let ((k, a, b, s), x): ((u16, u8, u8, u8), i64) =
                        serde_json::from_value(entry.clone()).unwrap();
                    (k, a, b, s, x)
                } else {
                    serde_json::from_value::<(u16, u8, u8, u8, i64)>(entry.clone()).unwrap()
                };
                emit(e, k, a, b, s, x);
            }
        } else {
            let obj: HMap = serde_json::from_value(m.clone()).unwrap();
            assert!(!obj.pairs.is_empty());
            let mut pairs = BTreeSet::new();
            for p in obj.pairs {
                assert!(!p.entries.is_empty() && pairs.insert((p.epsilon, p.pair_mask)));
                for (a, b, s, r, c, d) in p.entries {
                    assert!(!d.starts_with('-'));
                    let x = (residue(&r) + 41224 * residue(&c)) % P * inverse(residue(&d)) % P;
                    emit(p.epsilon, p.pair_mask, a, b, s, x);
                }
            }
        }
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    if a.get(2).is_some_and(|s| s == "--hom6" || s == "--hom8") {
        assert_eq!(a.len(), 4);
        higher_json(&a[1], if a[2] == "--hom6" { 6 } else { 8 }, &a[3]);
        return;
    }
    if a.get(2).is_some_and(|s| s == "--j4") {
        assert_eq!(a.len(), 3);
        modular_template(
            &a[1],
            4,
            "412decc9863ac4e8417b06499d0ed0aa7b97767b07c72b59ba4659b9a777db0f",
        );
        return;
    }
    if a.get(2).is_some_and(|s| s == "--j6" || s == "--j8") {
        assert_eq!(a.len(), 4);
        modular_template(&a[1], if a[2] == "--j6" { 6 } else { 8 }, &a[3]);
        return;
    }
    assert!(
        a.len() == 2 || a.len() == 3,
        "hom_input JSON [--single-control]"
    );
    let control = a.get(2).is_some_and(|s| s == "--single-control");
    let hom4 = a.get(2).is_some_and(|s| s == "--hom4");
    assert_eq!(control || hom4, a.len() == 3);
    let json = fs::read(&a[1]).unwrap();
    if hom4 {
        assert_eq!(
            format!("{:x}", Sha256::digest(&json)),
            "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e"
        );
    }
    let v: Packet = serde_json::from_slice(&json).unwrap();
    assert_eq!(
        v.maps.len(),
        if control {
            1
        } else if hom4 {
            13
        } else {
            8
        }
    );
    let mut ids = BTreeSet::new();
    println!("map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue");
    for m in v.maps {
        assert!(
            !m.map_id.is_empty()
                && m.map_id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
        );
        assert!(ids.insert(m.map_id.clone()));
        assert!(!m.pairs.is_empty());
        let mut pairs = BTreeSet::new();
        for p in m.pairs {
            assert!(
                [-1, 1].contains(&p.epsilon)
                    && p.pair_mask.count_ones() == if hom4 { 4 } else { 2 }
                    && pairs.insert((p.epsilon, p.pair_mask))
            );
            assert!(!p.entries.is_empty());
            let mut keys = BTreeSet::new();
            for (i, j, s, r, c, d) in p.entries {
                assert!(i < j && j < 11 && s < 32 && keys.insert((i, j, s)));
                assert!(!d.starts_with('-'));
                let w = (residue(&r) + 41224 * residue(&c)) % P * inverse(residue(&d)) % P;
                println!(
                    "{}\t{}\t{}\t{i}\t{j}\t{s}\t{w}",
                    m.map_id, p.epsilon, p.pair_mask
                );
            }
        }
    }
}
