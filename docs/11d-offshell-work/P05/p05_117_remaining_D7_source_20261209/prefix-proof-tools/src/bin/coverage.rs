// Sum only authenticated cache hits. Missing keys remain explicit.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path};
const P: u64 = 65521;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        6,
        "stencil sha cache-root manifest-sha missing-output"
    );
    let st = fs::read(&a[1]).unwrap();
    assert_eq!(h(&st), a[2]);
    let z: Vec<(u32, u32)> = serde_json::from_slice(&st).unwrap();
    assert!(z.windows(2).all(|w| w[0].0 < w[1].0));
    let root = Path::new(&a[3]);
    let mf = fs::read(root.join("manifest.json")).unwrap();
    assert_eq!(h(&mf), a[4]);
    let v: Value = serde_json::from_slice(&mf).unwrap();
    let mut miss = vec![];
    let (mut found, mut zeros, mut dot) = (0, 0, 0u64);
    for i in 0..320 {
        let lo = z.partition_point(|x| x.0 >> 22 < i);
        let hi = z.partition_point(|x| x.0 >> 22 <= i);
        if lo == hi {
            continue;
        }
        let b = fs::read(root.join(format!("{i:03}.bin"))).unwrap();
        let meta = &v["groups"][i as usize];
        assert_eq!(meta[0], i);
        assert_eq!(meta[1], b.len() / 6);
        assert_eq!(meta[2], h(&b));
        let pairs = b
            .chunks_exact(6)
            .map(|c| {
                (
                    u32::from_le_bytes(c[..4].try_into().unwrap()),
                    u16::from_le_bytes(c[4..].try_into().unwrap()),
                )
            })
            .collect::<Vec<_>>();
        for &(k, w) in &z[lo..hi] {
            assert!(w > 0 && w < 65521);
            match pairs.binary_search_by_key(&k, |x| x.0) {
                Ok(j) => {
                    let value = pairs[j].1;
                    found += 1;
                    zeros += usize::from(value == 0);
                    dot = (dot + w as u64 * value as u64) % P
                }
                Err(_) => miss.push((k, w)),
            }
        }
    }
    assert_eq!(found + miss.len(), z.len());
    let mb = serde_json::to_vec(&miss).unwrap();
    fs::write(&a[5], &mb).unwrap();
    println!("{}",serde_json::to_string_pretty(&json!({"keys":z.len(),"hits":found,"explicit_zeros":zeros,"missing":miss.len(),"signed_hit_subtotal":dot,"result":if miss.is_empty(){Some(dot)}else{None},"stencil_sha":a[2],"cache_sha":a[4],"missing_sha":h(&mb)})).unwrap());
}
