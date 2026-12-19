mod fr {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    use std::collections::BTreeSet;
    type K = (u16, Src);
    type G = Map<usize, i64>;
    const PP: i64 = P as i64;
    const MAX_LIVE: usize = 2_000_000;
    const MAX_UPDATES: usize = 100_000_000;
    fn fm(z: i64) -> i64 {
        z.rem_euclid(PP)
    }
    fn pow(mut z: i64, mut n: i64) -> i64 {
        let mut x = 1;
        while n > 0 {
            if n & 1 != 0 {
                x = fm(x * z);
            }
            z = fm(z * z);
            n >>= 1;
        }
        x
    }
    fn md(q: Q) -> i64 {
        fm((q.0 as i64) * pow(fm(q.1 as i64), PP - 2))
    }
    fn pu<T: Ord>(a: &mut Map<T, i64>, k: T, x: i64) {
        let y = fm(a.get(&k).copied().unwrap_or(0) + x);
        if y == 0 {
            a.remove(&k);
        } else {
            a.insert(k, y);
        }
    }
    fn act(x: K, r: usize, up: bool, ids: &[usize]) -> Map<K, i64> {
        let (mask, g) = x;
        let mut z = Map::new();
        let (e, f) = root(r, up);
        for (g2, c) in roots(g, r, up) {
            pu(&mut z, (mask, g2), md(c));
        }
        for (j, &v) in ids.iter().enumerate() {
            if mask >> j & 1 == 0 {
                continue;
            }
            if let Some((t, c)) = ss(v, e, f) {
                let k = ids.binary_search(&t).unwrap();
                let n = mask ^ (1 << j);
                if n & (1 << k) == 0 {
                    let sg = sign(
                        ((mask & ((1 << j) - 1)).count_ones() + (n & ((1 << k) - 1)).count_ones())
                            as u32,
                    );
                    pu(&mut z, (n | (1 << k), g), md(c * sg));
                }
            }
        }
        z
    }

    include!("mark.inc");
}
fn main(){fr::marked_native();}
