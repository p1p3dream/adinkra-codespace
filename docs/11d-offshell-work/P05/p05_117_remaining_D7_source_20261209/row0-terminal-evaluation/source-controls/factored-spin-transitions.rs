// Signed right-Clifford lookup, independent of physical inputs or momentum rows.
use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as M, env, fs, time::Instant};
const P: u32 = 65521;
type S = Vec<(usize, u32)>;
type Tab = Vec<S>;
#[derive(Deserialize)]
struct T {
    primitive: Vec<Tab>,
    actions: Vec<Act>,
}
#[derive(Deserialize)]
struct Act {
    right: Vec<(usize, usize, u32)>,
}
fn mul(x: u32, y: u32) -> u32 {
    x * y % P
}
fn sign(x: u32, i: usize) -> u32 {
    if i.count_ones() % 2 == 1 {
        (P - x) % P
    } else {
        x
    }
}
fn put(z: &mut M<usize, u32>, k: usize, x: u32) {
    let v = (z.get(&k).copied().unwrap_or(0) + x) % P;
    if v == 0 {
        z.remove(&k);
    } else {
        z.insert(k, v);
    }
}
struct Fac {
    left: Tab,
    right: Tab,
    cross: Vec<Vec<(usize, usize, u32)>>,
}
fn build(t: &T, a: usize) -> Fac {
    let op = &t.actions[a];
    let mut c = M::<(usize, usize), u32>::new();
    let mut left = vec![S::new(); 256];
    let mut right = left.clone();
    for &(i, j, v) in &op.right {
        if (i < 16) != (j < 16) {
            let (k, w) = if i < 16 {
                ((i, j), v)
            } else {
                ((j, i), (P - v) % P)
            };
            let n = c.entry(k).or_default();
            *n = (*n + w) % P;
        }
    }
    for u in 0..256 {
        let mut l = M::new();
        let mut r = M::new();
        for &(i, j, w) in &op.right {
            if (i < 16) != (j < 16) {
                continue;
            }
            let z = if i < 16 { &mut l } else { &mut r };
            for &(v, x) in &t.primitive[i][u] {
                for &(k, y) in &t.primitive[j][v] {
                    put(z, k, mul(w, mul(x, y)));
                }
            }
        }
        left[u] = l.into_iter().collect();
        right[u] = r.into_iter().collect();
    }
    let cross = (0..256)
        .map(|t0| {
            let mut v = Vec::new();
            for (&(i, j), &c) in &c {
                if c != 0 {
                    for &(t1, sg) in &t.primitive[i][t0] {
                        v.push((t1, j, sign(mul(c, sg), t1)));
                    }
                }
            }
            v
        })
        .collect();
    Fac { left, right, cross }
}
fn fast(t: &T, f: &Fac, ix: usize, ux: usize, mut put: impl FnMut(usize, u32)) {
    for &(y, c) in &f.left[ix] {
        put(y * 256 + ux, c)
    }
    for &(y, c) in &f.right[ux] {
        put(ix * 256 + y, c)
    }
    for &(i, j, c) in &f.cross[ix] {
        for &(u, d) in &t.primitive[j][ux] {
            put(i * 256 + u, mul(c, d));
        }
    }
}
fn slow(t: &T, a: usize, ix: usize, ux: usize, mut put: impl FnMut(usize, u32)) {
    for &(i, j, v) in &t.actions[a].right {
        let (k, p) = if i < 16 { (ix, 0) } else { (ux, ix) };
        for &(v1, c1) in &t.primitive[i][k] {
            let (t1, u1) = if i < 16 { (v1, ux) } else { (ix, v1) };
            let (k2, p2) = if j < 16 { (t1, 0) } else { (u1, t1) };
            for &(v2, c2) in &t.primitive[j][k2] {
                let (tx, uy) = if j < 16 { (v2, u1) } else { (t1, v2) };
                put(tx * 256 + uy, mul(v, mul(sign(c1, p), sign(c2, p2))))
            }
        }
    }
}
fn main() {
    let bytes = fs::read(env::args().nth(1).unwrap()).unwrap();
    let h = format!("{:x}", Sha256::digest(&bytes));
    assert_eq!(
        h,
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1"
    );
    let t: T = serde_json::from_slice(&bytes).unwrap();
    for op in &t.primitive {
        for (k, row) in op.iter().enumerate() {
            assert!(row.iter().all(|(y, _)| (k ^ y).count_ones() % 2 == 1))
        }
    }
    let all = (0..45).map(|a| build(&t, a)).collect::<Vec<_>>();
    let ts = Instant::now();
    let mut n = 0;
    let mut bound = 0;
    let mut dig = Sha256::new();
    let mut both = [0; 2];
    for (a, f) in all.iter().enumerate() {
        for ix in 0..256 {
            let mut charge = 0;
            for ux in 0..256 {
                let mut z = M::new();
                slow(&t, a, ix, ux, |k, c| {
                    put(&mut z, k, c);
                    both[0] += 1;
                    charge += 1;
                });
                let mut w = M::new();
                fast(&t, f, ix, ux, |k, c| {
                    put(&mut w, k, c);
                    both[1] += 1;
                    charge += 1;
                });
                assert_eq!(z, w);
                n += 1;
                dig.update((z.len() as u32).to_le_bytes());
                for (k, v) in z {
                    dig.update((k as u16).to_le_bytes());
                    dig.update((v as u16).to_le_bytes());
                }
            }
            bound = bound.max(charge);
            assert!(charge < 2_000_000);
        }
    }
    println!(
        "{}",
        serde_json::json!({"scope":"all primitive-right action transitions only, independent of row0 and physical seed","field":P,"equal_inputs":n,"literal_and_factored_emissions":both,"max_comparison_emissions_per_256_pair_block":bound,"ordered_outputs_sha":format!("{:x}",dig.finalize()),"seconds":ts.elapsed().as_secs_f64()})
    )
}
