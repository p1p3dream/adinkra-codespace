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
    let mut table = M::<W, Vec<Vec<i64>>>::new();
    for h in [
        [0; 5],
        [1; 5],
        [2; 5],
        [2, 2, 0, 0, 0],
        [3; 5],
        [3, 3, 1, 1, 1],
        [4; 5],
    ] {
        let mut b = vec![vec![0i64; 33]; 11];
        for k in 0..=16 {
            if k % 2 != h[0] as usize % 2 {
                continue;
            }
            for (w, n) in &c[k] {
                let (u, a) = sort(std::array::from_fn(|i| rho[i] + h[i] + w[i]), true);
                if a != 0 && u[1..] == rho[1..] && u[0] >= rho[0] {
                    let d = ((u[0] - rho[0]) / 2) as usize;
                    b[d][k] += a * n;
                }
            }
            b[0][k] = m(h, k as i32);
            for d in 0..11 {
                assert!(b[d][k] >= 0);
                b[d][32 - k] = b[d][k]
            }
        }
        table.insert(h, b);
    }
    let mut total = [0; 5];
    for e in [3, 5, 11] {
        let mut t = [0i64; 5];
        for j in 0..=(35 - e) / 2 {
            let k = e + 2 * j;
            let a = |h: W, k: usize| {
                if k > 32 {
                    0
                } else {
                    (0..=j.min(10))
                        .filter(|i| (j - i) % 2 == 0)
                        .map(|i| table[&h][i][k])
                        .sum::<i64>()
                }
            };
            let s = [
                a([3; 5], k),
                a([3, 3, 1, 1, 1], k),
                a([2; 5], k + 1) + a([2, 2, 0, 0, 0], k + 1) - a([1; 5], k + 2) + a([0; 5], k + 3),
                a([4; 5], k - 1),
                a([3; 5], k - 2),
            ];
            println!("{e} p^{j} t{k}: {s:?}");
            for i in 0..5 {
                t[i] += s[i]
            }
        }
        println!(
            "lead {e} totals {t:?} source-net {} out {}",
            t[0] + t[1] - t[2],
            t[3] + t[4]
        );
        for i in 0..5 {
            total[i] += t[i]
        }
    }
    println!("total {total:?}");
}
