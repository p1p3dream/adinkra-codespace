// Index sealed term proofs without opening a seed. The index contains observations,
// including measured zero. Absence is not zero.
use serde::de::{DeserializeSeed, SeqAccess, Visitor};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    env, fmt, fs,
    io::{BufReader, BufWriter, Read, Write},
    path::Path,
};
struct Scan<'a>(&'a mut [BufWriter<fs::File>]);
impl<'de> Visitor<'de> for Scan<'_> {
    type Value = (usize, u64);
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("term records")
    }
    fn visit_seq<S: SeqAccess<'de>>(self, mut seq: S) -> Result<Self::Value, S::Error> {
        let mut n = 0;
        let mut dot = 0u64;
        while let Some([k, w, r, x, sz]) = seq.next_element::<[u32; 5]>()? {
            assert!(
                k >> 28 <= 4 && w > 0 && r < 65521 && w < 65521 && w * r % 65521 == x && sz <= 256
            );
            let o = &mut self.0[(k >> 22) as usize];
            o.write_all(&k.to_le_bytes()).unwrap();
            o.write_all(&(r as u16).to_le_bytes()).unwrap();
            n += 1;
            dot = (dot + x as u64) % 65521;
        }
        Ok((n, dot))
    }
}
impl<'de> DeserializeSeed<'de> for Scan<'_> {
    type Value = (usize, u64);
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> Result<Self::Value, D::Error> {
        d.deserialize_seq(self)
    }
}
fn digest(p: &str) -> String {
    let mut f = fs::File::open(p).unwrap();
    let mut h = Sha256::new();
    let mut b = [0; 65536];
    loop {
        let n = f.read(&mut b).unwrap();
        if n == 0 {
            break;
        }
        h.update(&b[..n]);
    }
    format!("{h:x}", h = h.finalize())
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let root = Path::new(&a[2]);
    fs::create_dir(root).unwrap();
    let mut buckets = (0..320)
        .map(|i| BufWriter::new(fs::File::create(root.join(format!("{i}.stage"))).unwrap()))
        .collect::<Vec<_>>();
    let mut inputs = vec![];
    for line in fs::read_to_string(&a[1]).unwrap().lines() {
        let v = line.split('\t').collect::<Vec<_>>();
        assert_eq!(v.len(), 4);
        assert_eq!(digest(v[1]), v[3]);
        let rec: Value = serde_json::from_reader(fs::File::open(v[1]).unwrap()).unwrap();
        let ts = rec["terms_sha"].as_str().unwrap();
        assert_eq!(digest(v[2]), ts);
        assert_eq!(
            rec["seed_sha"],
            "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
        );
        assert_eq!(rec["additional_scale"], 1);
        let mut de = serde_json::Deserializer::from_reader(BufReader::with_capacity(
            262144,
            fs::File::open(v[2]).unwrap(),
        ));
        let (n, s) = Scan(&mut buckets).deserialize(&mut de).unwrap();
        de.end().unwrap();
        assert_eq!(rec["rows"], n);
        assert_eq!(rec["normalized_ell"], s);
        inputs.push(json!({"i":v[0],"receipt_sha":v[3],"terms_sha":ts,"count":n}));
    }
    for mut b in buckets {
        b.flush().unwrap();
    }
    let (mut n, mut z, mut dup) = (0, 0, 0);
    let mut groups = vec![];
    for i in 0..320 {
        let f = root.join(format!("{i}.stage"));
        let bytes = fs::read(&f).unwrap();
        assert!(bytes.len() % 6 == 0 && bytes.len() / 6 <= 1_000_000);
        let mut v = bytes
            .chunks_exact(6)
            .map(|c| {
                (
                    u32::from_le_bytes(c[..4].try_into().unwrap()),
                    u16::from_le_bytes(c[4..].try_into().unwrap()),
                )
            })
            .collect::<Vec<_>>();
        v.sort_unstable();
        let mut prev = None;
        let out = root.join(format!("{i:03}.bin"));
        let mut o = BufWriter::new(fs::File::create(&out).unwrap());
        let mut m = 0;
        for (k, r) in v {
            assert_eq!(k >> 22, i);
            if let Some((pk, pr)) = prev {
                if pk == k {
                    assert_eq!(pr, r, "incompatible raw values on same key {k}");
                    dup += 1;
                    continue;
                }
            }
            prev = Some((k, r));
            o.write_all(&k.to_le_bytes()).unwrap();
            o.write_all(&r.to_le_bytes()).unwrap();
            n += 1;
            m += 1;
            z += (r == 0) as usize;
        }
        o.flush().unwrap();
        groups.push(json!([i, m, digest(out.to_str().unwrap())]));
        fs::remove_file(f).unwrap();
    }
    let finalr = json!({"format":"320 buckets selected by key>>22; sorted little-endian records (u32 key,u16 raw); absent is unknown","inputs":inputs,"distinct":n,"stored_zero":z,"repeated_agree":dup,"groups":groups});
    fs::write(
        root.join("manifest.json"),
        serde_json::to_vec_pretty(&finalr).unwrap(),
    )
    .unwrap();
    println!("distinct={n} explicit_zero={z} matching_repeats={dup}");
}
