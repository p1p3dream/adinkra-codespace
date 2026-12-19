use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs};
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3);
    let bytes = fs::read(&a[1]).unwrap();
    assert_eq!(
        sha(&bytes),
        "b536d3831362b5a32235dc555f13f0d5797a6ef72f9a344b5c2565735c4aed85"
    );
    let d: Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(d["rank"], 89);
    assert_eq!(d["det_mod"], 33093);
    let ds = fs::read(&a[2]).unwrap();
    let den: Value = serde_json::from_slice(&ds).unwrap();
    assert_eq!(den["entries"], 216712);
    let denominators: Vec<_> = den["distinct_denominators"]
        .as_object()
        .unwrap()
        .keys()
        .map(|k| {
            let n = k.parse::<i128>().unwrap();
            assert!(n % 65521 != 0 && n % 65537 != 0);
            json!([k, n % 65521, n % 65537])
        })
        .collect();
    assert_eq!(denominators.len(), 4);
    let rows: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
    let basis: Vec<usize> = serde_json::from_value(d["minor_rows"].clone()).unwrap();
    let positions: BTreeSet<_> = basis.iter().copied().collect();
    assert_eq!(positions.len(), 89);
    let cols: Vec<usize> = serde_json::from_value(d["minor_columns"].clone()).unwrap();
    assert_eq!(cols.len(), 89);
    let f = (0..90).find(|x| !cols.contains(x)).unwrap();
    let mut picks = vec![];
    for (count, full) in [(1, true), (3, true), (1, false), (3, false)] {
        let v: Vec<_> = rows
            .iter()
            .enumerate()
            .filter(|&(i, &[r, _, _, m])| {
                !positions.contains(&i)
                    && u32::from(r) + 16 - m.count_ones() == count
                    && (m == 65535) == full
            })
            .map(|(i, _)| i)
            .collect();
        for i in [v.len() / 4, 3 * v.len() / 4] {
            assert!(v.len() >= 2);
            picks.push(v[i]);
        }
    }
    let ordinals: Vec<_> = basis.iter().copied().chain(picks.iter().copied()).collect();
    assert_eq!(ordinals.iter().collect::<BTreeSet<_>>().len(), 97);
    let coords: Vec<_> = ordinals.iter().map(|&i| rows[i]).collect();
    let tsv = coords
        .iter()
        .map(|a| format!("{}\t{}\t{}\t{}\n", a[0], a[1], a[2], a[3]))
        .collect::<String>();
    println!(
        "{}",
        json!({"base_matrix":sha(&bytes),"denominator_receipt_sha":sha(&ds),"denominator_mod65521_mod65537":denominators,"pivot_original_rows":basis,"pivot_original_columns":cols,"free_column":f,"append_original_rows":picks,"physical_input_tsv":tsv,"tsv_sha":sha(tsv.as_bytes()),"physical_reads":0,"operation":"plan only; no complement evaluation"})
    );
}
