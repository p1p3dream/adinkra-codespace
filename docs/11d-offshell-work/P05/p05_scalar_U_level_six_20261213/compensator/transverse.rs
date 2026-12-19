// B4 exterior spin powers in doubled orthogonal weights.
use std::collections::BTreeMap;
type W = [i32; 4];
fn main() {
    let mut polys = vec![BTreeMap::new(); 5];
    polys[0].insert([0; 4], 1i64);
    for b in 0..16 {
        let w: W = std::array::from_fn(|i| 1 - 2 * ((b >> i) & 1));
        for k in (1..=4).rev() {
            for (x, m) in polys[k - 1].clone() {
                let z: W = std::array::from_fn(|i| x[i] + w[i]);
                *polys[k].entry(z).or_default() += m;
            }
        }
    }
    let rho = [7, 5, 3, 1];
    let mut irreps = vec![];
    for (k, s) in polys.into_iter().enumerate() {
        let mut out = BTreeMap::new();
        for (w, m) in s {
            let mut x: W = std::array::from_fn(|i| w[i] + rho[i]);
            let mut e = 1;
            for z in &mut x {
                if *z < 0 {
                    *z = -*z;
                    e = -e;
                }
            }
            for i in 0..4 {
                for j in i + 1..4 {
                    if x[i] < x[j] {
                        x.swap(i, j);
                        e = -e;
                    }
                }
            }
            if x[3] == 0 || x.windows(2).any(|v| v[0] == v[1]) {
                continue;
            }
            let z: W = std::array::from_fn(|i| x[i] - rho[i]);
            *out.entry(z).or_insert(0) += e * m;
        }
        out.retain(|_, m| *m != 0);
        assert!(out.values().all(|x| *x > 0));
        println!("wedge {k}: {out:?}");
        irreps.push(out);
    }
    for k in 0..=2 {
        assert!(irreps[k].keys().all(|z| !irreps[k + 2].contains_key(z)));
    }
}
