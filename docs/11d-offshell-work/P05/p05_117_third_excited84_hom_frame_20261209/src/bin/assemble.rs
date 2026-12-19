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
        "OLD_PACKAGE_DIR OLD_MAP_DIR NEW_DIR ROSTER OUT_DIR"
    );
    let [pin, old, new, roster, out] = [&a[1], &a[2], &a[3], &a[4], &a[5]].map(Path::new);
    assert_eq!(
        sha(&read(&pin.join("SHA256SUMS"))),
        "9c600db47968a891e4c37b278c3aeb24b5a8ae8ca08b1cc6db87c73a40ba2907"
    );
    let pins = fs::read_to_string(pin.join("SHA256SUMS")).unwrap();
    let r = read(roster);
    assert_eq!(
        sha(&r),
        "efdc0ab70672ef7e1f36078f51c337f5b8f60b86b8311f0346028ff16e512d35"
    );
    let r = std::str::from_utf8(&r).unwrap();
    let families = BTreeMap::from([
        (120, [1, 1, 1, 0, 0]),
        (210, [1, 1, 1, 1, 0]),
        (945, [2, 1, 1, 0, 0]),
        (1728, [2, 1, 1, 1, 0]),
        (4312, [3, 1, 1, 0, 0]),
        (8085, [3, 1, 1, 1, 0]),
        (14784, [4, 1, 1, 0, 0]),
        (28160, [4, 1, 1, 1, 0]),
    ]);
    let mut audit = vec![];
    for (j, got) in [(1, 4), (3, 16), (5, 30), (7, 38)] {
        let f = format!("j{j}-index.jsonl");
        let ix = read(&pin.join("15400").join(&f));
        assert!(
            pins.lines()
                .any(|s| s == format!("{}  15400/{f}", sha(&ix)))
        );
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
                let kind = d["source"].as_u64().unwrap();
                assert_eq!(k == 1, kind == 14784 || kind == 28160);
                let w = families[&kind];
                assert_eq!(d["highest_weight"], json!(w.map(|x| 2 * x)));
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
                fs::write(out.join(name), data).unwrap();
                assert!(all.insert((gp, kind), p).is_none());
            }
        }
        assert_eq!(all.len(), 16);
        assert_eq!(ids.len(), got);
        let listing = all.values().map(|p| format!("{p}\n")).collect::<String>();
        fs::write(out.join(&f), &listing).unwrap();
        audit.push(json!({"index":f,"sha":sha(listing.as_bytes()),"grade":j,"inherited_directions":n[0],"new_directions":n[1],"systems":all.len()}));
    }
    println!(
        "{}",
        json!({"grades":audit,"scope":"highest source chart only; no marked atlas or physical values","physical_reads":0})
    );
}
