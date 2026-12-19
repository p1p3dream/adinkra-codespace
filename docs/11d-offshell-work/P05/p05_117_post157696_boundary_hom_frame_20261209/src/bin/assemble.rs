use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
};
fn sha(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn read(p: &Path) -> Vec<u8> {
    fs::read(p).unwrap()
}
fn seal(p: &Path, data: &[u8]) {
    assert!(!p.exists());
    let tmp = p.with_extension("partial");
    assert!(!tmp.exists());
    fs::write(&tmp, data).unwrap();
    fs::rename(tmp, p).unwrap();
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        6,
        "PRIOR_PACKAGE OLD_UNPACKED NEW_DIR ROSTER OUT_DIR"
    );
    let [pin, old, new, roster, out] = [&a[1], &a[2], &a[3], &a[4], &a[5]].map(Path::new);
    let r = read(roster);
    let mark = sha(&r);
    let r = std::str::from_utf8(&r).unwrap();
    let (dim, prior, base, widths, fresh, ns): (_, _, _, _, &[u64], _) = match mark.as_str() {
        "dc38b2e8d7ab61b6bb6ad095acaeef2e790f91eff5ab38e22b68037c45023d07" => (
            91960,
            "3e4a174706179dad0537c2d7f977d5cf116d985abdeee3e5bd0ead8f9fe83ce9",
            "28798",
            [2, 8, 16, 24],
            &[1782, 12870, 48510],
            24,
        ),
        "e2b30b47b714db74c39fc2fc56264d2ad4a409adf2af8ef166556f18e999d112" => (
            181545,
            "f4313e920c08b82de761f8e0b1bf6ef526c3c46ee28e7fb1e2f706d1ff624c3d",
            "",
            [4, 16, 30, 40],
            &[42120, 81081],
            20,
        ),
        _ => panic!("unknown roster"),
    };
    let pin_bytes = read(&pin.join("SHA256SUMS"));
    assert_eq!(sha(&pin_bytes), prior);
    let pins = std::str::from_utf8(&pin_bytes).unwrap();
    let mut audit = vec![];
    let mut ordinals = String::from("ordinal\tgrade\tmap_id\n");
    let mut ordinal: usize = 0;
    for (j, got) in [1, 3, 5, 7].into_iter().zip(widths) {
        let f = format!("j{j}-index.jsonl");
        let ix = read(&pin.join(base).join(&f));
        let old_index_name = if base.is_empty() {
            f.clone()
        } else {
            format!("{base}/{f}")
        };
        let ix_sha = sha(&ix);
        assert!(pins.lines().any(|s| {
            s.split_once("  ")
                .is_some_and(|(a, b)| a == ix_sha && b.trim_start_matches("./") == old_index_name)
        }));
        let nx = read(&new.join(&f));
        let mut all = BTreeMap::new();
        let mut ids = BTreeSet::new();
        let mut n = [0, 0];
        for (k, (input, directory)) in [(&ix, old), (&nx, new)].into_iter().enumerate() {
            for line in std::str::from_utf8(input).unwrap().lines() {
                let p: Value = serde_json::from_str(line).unwrap();
                let name = p["file"].as_str().unwrap();
                let data = read(&directory.join(name));
                assert_eq!(sha(&data), p["sha"].as_str().unwrap());
                let d: Value = serde_json::from_slice(&data).unwrap();
                let gp = d["geometry"].as_i64().unwrap();
                assert!((0..=1).contains(&gp));
                assert_eq!(d["degree"], j);
                assert_eq!(d["prime"], 65521);
                assert_eq!(d["physical_creator_sheet"], "odd 5-bit masks");
                assert_eq!(
                    d["literal_creator_slots"],
                    json!([1, 2, 4, 7, 8, 11, 13, 14, 16, 19, 21, 22, 25, 26, 28, 31])
                );
                assert_eq!(
                    d["root_order"],
                    "same exact R(a,b) as archived highest solver"
                );
                let kind = d["source"].as_u64().unwrap();
                assert_eq!(k == 1, fresh.contains(&kind));
                let w: [i64; 5] = serde_json::from_value(d["highest_weight"].clone()).unwrap();
                assert!(w.iter().all(|x| x % 2 == 0));
                let w = w.map(|x| x / 2);
                assert_eq!(name, format!("j{j}-g{gp}-s{kind}.json"));
                let pre = format!("Fock1/geom{gp} {kind} {w:?} ");
                let line = r.lines().find(|s| s.starts_with(&pre)).unwrap();
                let grades: Vec<usize> =
                    serde_json::from_str(line.split_once("grades ").unwrap().1).unwrap();
                let maps = d["maps"].as_array().unwrap();
                assert_eq!(grades[j], maps.len());
                assert_eq!(d["expected_nullity"], maps.len());
                assert_ne!(d["pivot_order_minor_det"], 0);
                for (i, mp) in maps.iter().enumerate() {
                    let id = format!("j{j}-g{gp}-s{kind}-k{i}");
                    assert_eq!(mp["map_id"], id);
                    assert!(ids.insert(id));
                }
                n[k] += maps.len();
                seal(&out.join(name), &data);
                assert!(all.insert((gp, kind), p).is_none());
            }
        }
        assert_eq!(all.len(), ns);
        assert_eq!(ids.len(), got);
        assert_eq!(n[1], if j == 7 { 2 } else { 0 });
        let start = ordinal;
        for id in ids {
            ordinals.push_str(&format!("{ordinal}\t{j}\t{id}\n"));
            ordinal += 1;
        }
        let listing = all.values().map(|p| format!("{p}\n")).collect::<String>();
        seal(&out.join(&f), listing.as_bytes());
        audit.push(json!({"index":f,"sha":sha(listing.as_bytes()),"prior_index_sha":ix_sha,"grade":j,"ordinal_start":start,"ordinal_end_exclusive":ordinal,"inherited_directions":n[0],"new_directions":n[1],"systems":all.len()}));
    }
    assert_eq!(ordinal, widths.iter().sum::<usize>());
    seal(&out.join("ordinals.tsv"), ordinals.as_bytes());
    println!(
        "{}",
        json!({"dimension":dim,"grades":audit,"ordinals_sha":sha(ordinals.as_bytes()),"roster_sha":mark,"prior_manifest_sha":prior,"scope":"highest source chart only; no marked atlas or physical values","physical_reads":0})
    );
}
