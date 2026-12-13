// Independent streaming check of produced values. Does not open the physical seed.
use serde::de::{DeserializeSeed, SeqAccess, Visitor};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    env, fmt, fs,
    io::{self, BufReader, Read},
};
type Tab = BTreeMap<u32, u32>;
struct Rows<'a> {
    z: &'a Tab,
}
struct HashRead<R> {
    r: R,
    h: Sha256,
}
impl<R: Read> Read for HashRead<R> {
    fn read(&mut self, b: &mut [u8]) -> io::Result<usize> {
        let n = self.r.read(b)?;
        self.h.update(&b[..n]);
        Ok(n)
    }
}
impl<'de> Visitor<'de> for Rows<'_> {
    type Value = Value;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("chart-ordered term records")
    }
    fn visit_seq<S: SeqAccess<'de>>(self, mut s: S) -> Result<Value, S::Error> {
        let (mut n, mut dots, mut keys, mut slots) = (0u64, 0u64, Sha256::new(), 0u64);
        let mut bymask = BTreeMap::<u32, [u64; 3]>::new();
        let mut prior = None;
        while let Some([k, v, raw, term, sz]) = s.next_element::<[u32; 5]>()? {
            let (r, t, u, w) = (k >> 28, (k >> 16) & 255, (k >> 8) & 255, k & 255);
            let order = (t, u.count_ones() % 2, k);
            assert!(prior.is_none_or(|prev| prev < order));
            prior = Some(order);
            assert!(
                r <= 4
                    && (1..65521).contains(&v)
                    && raw < 65521
                    && term == v * raw % 65521
                    && sz <= 256
            );
            if [63, 192].contains(&w) {
                assert_eq!(self.z.get(&k).copied().unwrap_or(0), raw);
                let e = bymask.entry(w).or_default();
                e[0] += 1;
                e[1] += (raw != 0) as u64;
                e[2] = (e[2] + term as u64) % 65521;
            }
            keys.update((k as u64).to_le_bytes());
            keys.update(v.to_le_bytes());
            slots += sz as u64;
            n += 1;
            dots = (dots + term as u64) % 65521;
        }
        Ok(
            json!({"rows":n,"chart_sorted_keyweight_sha":format!("{:x}",keys.finalize()),"signed":dots,"slots":slots,"archived_masks_count_nonzero_dot":bymask}),
        )
    }
}
impl<'de> DeserializeSeed<'de> for Rows<'_> {
    type Value = Value;
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> Result<Value, D::Error> {
        d.deserialize_seq(self)
    }
}
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        6,
        "args: archived U84 json, terminal receipt, trusted receipt sha, terms json, signed stencil json"
    );
    let b = fs::read(&a[1]).unwrap();
    assert_eq!(
        sha(&b),
        "322e3b2d34b25049985f115ad5cd133bf229f90977b824745a1ec3c9d6aee050"
    );
    let table: Vec<[u32; 6]> = serde_json::from_slice(&b).unwrap();
    let z: Tab = table
        .into_iter()
        .map(|[r, j, t, u, w, v]| {
            assert!(w == 63 || w == 192);
            ((r << 28) | (j << 24) | (t << 16) | (u << 8) | w, v)
        })
        .collect();
    assert_eq!(z.len(), 13178);
    let b = fs::read(&a[2]).unwrap();
    assert_eq!(sha(&b), a[3]);
    let v: Value = serde_json::from_slice(&b).unwrap();
    let b = fs::read(&a[5]).unwrap();
    assert_eq!(
        sha(&b),
        "545c90f039cc8caca157178e63b8b47e1ca5856768171b28c3f01fedd2f0d0bc"
    );
    let st: Value = serde_json::from_slice(&b).unwrap();
    assert_eq!(v["tuple"], json!([3, 192, 24, 65535]));
    assert_eq!(v["stencil_receipt_sha"], sha(&b));
    assert_eq!(v["additional_scale"], 1);
    let mut input = HashRead {
        h: Sha256::new(),
        r: fs::File::open(&a[4]).unwrap(),
    };
    let mut d = serde_json::Deserializer::from_reader(BufReader::with_capacity(262144, &mut input));
    let mut result = Rows { z: &z }.deserialize(&mut d).unwrap();
    d.end().unwrap();
    assert_eq!(v["terms_sha"], format!("{:x}", input.h.finalize()));
    assert_eq!(result["rows"], v["rows"]);
    assert_eq!(result["rows"], st["rows"]);
    assert_eq!(result["signed"], v["normalized_ell"]);
    assert_eq!(result["slots"], v["native_slots"]);
    assert_eq!(
        result["chart_sorted_keyweight_sha"],
        st["row_sha_chart_order"]
    );
    result["receipt_sha"] = a[3].clone().into();
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
}
