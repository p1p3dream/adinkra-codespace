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
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        6,
        "OLD_INDEX_DIR OLD_MAP_DIR NEW_DIR ROSTER OUT_DIR"
    );
    let [pin, old, new, roster, out] = [&a[1], &a[2], &a[3], &a[4], &a[5]].map(Path::new);
    assert_eq!(
        sha(&read(&pin.join("SHA256SUMS"))),
        "2a713a4905ce0d3e2c9db629d3fc5dc85aba321caa410d996fd502741ce60364"
    );
    let pins = fs::read_to_string(pin.join("SHA256SUMS")).unwrap();
    let r = read(roster);
    assert_eq!(
        sha(&r),
        "da81050c24859a70f458ae7e1152e499b42c6033b5aa3605cb238e5ff3892b1d"
    );
    let r = std::str::from_utf8(&r).unwrap();
    let families = [
        (144, [3, 1, 1, 1]),
        (560, [3, 3, 1, 1]),
        (720, [5, 1, 1, 1]),
        (3696, [5, 3, 1, 1]),
        (2640, [7, 1, 1, 1]),
        (15120, [7, 3, 1, 1]),
        (7920, [9, 1, 1, 1]),
        (48048, [9, 3, 1, 1]),
    ];
    let mut audit = vec![];
    let mut ordinals = String::from("ordinal\tgrade\tmap_id\n");
    let mut ordinal = 0;
    for (j, got) in [(0, 2), (2, 14), (4, 34), (6, 56), (8, 33)] {
        let f = format!("j{j}-index.jsonl");
        let ix = read(&pin.join(&f));
        assert!(pins.lines().any(|s| s == format!("{}  {f}", sha(&ix))));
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
                assert!((0..=1).contains(&gp) && (j != 8 || gp == 0));
                assert_eq!(d["degree"], j);
                assert_eq!(d["prime"], 65521);
                assert_eq!(d["physical_creator_sheet"], "odd 5-bit masks");
                let kind = d["source"].as_u64().unwrap();
                assert_eq!(k == 1, kind == 7920 || kind == 48048);
                let b = d["source_last_weight"].as_i64().unwrap();
                assert!(b.abs() == 1);
                let x = families.iter().find(|&&(dim, _)| dim == kind).unwrap().1;
                let w = [x[0] as i64, x[1] as i64, x[2] as i64, x[3] as i64, b];
                assert_eq!(d["highest_weight"], json!(w));
                let sign = if b == 1 { "p" } else { "m" };
                assert_eq!(name, format!("j{j}-g{gp}-s{kind}{sign}.json"));
                let pre = format!("Fock1/geom{gp} {kind} {w:?} ");
                let line = r.lines().find(|s| s.starts_with(&pre)).unwrap();
                let grades: Vec<usize> =
                    serde_json::from_str(line.split_once("grades ").unwrap().1).unwrap();
                let maps = d["maps"].as_array().unwrap();
                assert_eq!(grades[j], maps.len());
                assert_eq!(d["expected_nullity"], maps.len());
                assert_ne!(d["pivot_order_minor_det"], 0);
                for (i, mp) in maps.iter().enumerate() {
                    let id = format!("j{j}-g{gp}-s{kind}{sign}-k{i}");
                    assert_eq!(mp["map_id"], id);
                    assert!(ids.insert(id));
                }
                n[k] += maps.len();
                fs::write(out.join(name), data).unwrap();
                assert!(all.insert((gp, kind, b), p).is_none());
            }
        }
        assert_eq!(all.len(), if j == 8 { 16 } else { 32 });
        assert_eq!(ids.len(), got);
        for id in ids {
            ordinals.push_str(&format!("{ordinal}\t{j}\t{id}\n"));
            ordinal += 1;
        }
        let listing = all.values().map(|p| format!("{p}\n")).collect::<String>();
        fs::write(out.join(&f), &listing).unwrap();
        audit.push(json!({"index":f,"sha":sha(listing.as_bytes()),"grade":j,"inherited_directions":n[0],"new_directions":n[1],"systems":all.len()}));
    }
    assert_eq!(ordinal, 139);
    fs::write(out.join("ordinals.tsv"), &ordinals).unwrap();
    println!(
        "{}",
        json!({"grades":audit,"ordinals_sha":sha(ordinals.as_bytes()),"scope":"highest matrix chart only; no marked source or physical values","physical_reads":0})
    );
}
