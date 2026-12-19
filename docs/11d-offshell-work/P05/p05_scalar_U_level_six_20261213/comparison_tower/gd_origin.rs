use std::collections::BTreeMap as M;
type W = [i32; 5];
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
fn main() {
    let mut c = vec![M::new(); 17];
    c[0].insert([0; 5], 1i64);
    for m in 0..32 {
        for i in (1..17).rev() {
            let (l, t) = c.split_at_mut(i);
            for (w, n) in &l[i - 1] {
                *t[0]
                    .entry(std::array::from_fn(|j| {
                        w[j] + if m >> j & 1 == 1 { 1 } else { -1 }
                    }))
                    .or_default() += n
            }
        }
    }
    let rho = [9, 7, 5, 3, 1];
    let mut cache = M::<(W, usize), i64>::new();
    let mut m = |w: W, i: i32| -> i64 {
        if i < 0 || i > 32 {
            return 0;
        }
        let d = i.min(32 - i) as usize;
        *cache.entry((w, d)).or_insert_with(|| {
            c[d].iter()
                .map(|(v, n)| {
                    let (u, b) = sort(std::array::from_fn(|j| v[j] + w[j] + rho[j]), true);
                    if u == rho {
                        b * n
                    } else {
                        0
                    }
                })
                .sum()
        })
    };
    let mut sums = [0; 8];
    for i in (1..=31).step_by(2) {
        let b = m([3; 5], i);
        let h = m([3, 3, 1, 1, 1], i);
        let l = m([2; 5], i + 1) - m([1; 5], i + 2) + m([0; 5], i + 3);
        let t = m([2, 2, 0, 0, 0], i + 1);
        let raw = b + h - l - t;
        let g = m([4; 5], i - 1);
        let d = m([3; 5], i - 2);
        let z = raw - g - d;
        println!("theta {i} B {b} I {h} Bbound {l} Ibound {t} raw {raw} G {g} D {d} surplus {z}");
        for (j, n) in [b, h, l, t, raw, g, d, z].into_iter().enumerate() {
            sums[j] += n
        }
    }
    println!("total {sums:?}");
}
