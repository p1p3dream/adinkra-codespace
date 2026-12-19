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
    for i in [3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31] {
        let mut v = vec![];
        for (w, k) in [
            ([3; 5], i),
            ([3, 3, 1, 1, 1], i),
            ([4; 5], i - 1),
            ([4, 4, 2, 2, 2], i - 1),
            ([4, 4, 0, 0, 0], i - 1),
            ([3; 5], i - 2),
            ([2; 5], i + 1),
            ([2, 2, 0, 0, 0], i + 1),
            ([1; 5], i + 2),
            ([0; 5], i + 3),
        ] {
            let mut a = m(w, k + 2);
            for j in 0..5 {
                for b in [-2, 2] {
                    let mut h = std::array::from_fn(|l| rho[l] + w[l]);
                    h[j] += b;
                    let (h, s) = sort(h, true);
                    if s != 0 {
                        a += s * m(std::array::from_fn(|l| h[l] - rho[l]), k + 2)
                    }
                }
            }
            v.push((m(w, k), a))
        }
        println!("theta {i} {v:?}");
    }
}
