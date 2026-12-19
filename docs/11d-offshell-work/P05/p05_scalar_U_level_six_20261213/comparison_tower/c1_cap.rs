use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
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
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
fn main() {
    let f = load("one_flip.log");
    let mut n = Ch::new();
    let mut raw = Ch::new();
    for i in 0..32 {
        plus(&mut n, wt(i), 1);
        for j in i..32 {
            plus(&mut n, sum(wt(i), wt(j)), -1);
            for k in j..32 {
                plus(&mut raw, sum(sum(wt(i), wt(j)), wt(k)), 1);
            }
        }
    }
    for k in 0..11 {
        let v = std::array::from_fn(|j| {
            if j == k / 2 {
                if k % 2 == 0 {
                    2
                } else {
                    -2
                }
            } else {
                0
            }
        });
        plus(&mut n, v, 1);
        for i in 0..32 {
            plus(&mut n, sum(wt(i), v), -1);
        }
    }
    plus(&mut n, [0; 5], -1);
    for (&w, &a) in &raw {
        plus(&mut n, w, a);
    }
    assert_eq!(n.values().sum::<i64>(), 5146);
    let y = prod(&f, &n);
    let raw = prod(&f, &raw);
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let mut b = Ch::new();
    for j in 0..32 {
        for k in j..32 {
            for h in k..32 {
                plus(&mut b, sum(sum(wt(j), wt(k)), wt(h)), 1);
            }
        }
    }
    let mut v = vec![[0; 5]];
    for i in 0..5 {
        for a in [-2, 2] {
            let mut k = [0; 5];
            k[i] = a;
            v.push(k);
        }
    }
    for (i, &x) in v.iter().enumerate() {
        for &z in &v[..i] {
            let u = sum(x, z);
            for j in 0..32 {
                plus(&mut b, sum(u, wt(j)), -1);
            }
        }
    }
    assert_eq!(b.values().sum::<i64>(), 4224);
    let mut z = Ch::new();
    let mut two = vec![];
    for i in 0..11 {
        for j in 0..=i {
            plus(&mut z, sum(v[i], v[j]), -1);
            if i == j {
                continue;
            }
            let t = sum(v[i], v[j]);
            two.push(t);
            for k in 0..j {
                for l in 0..k {
                    plus(&mut z, sum(t, sum(v[k], v[l])), -1);
                }
            }
        }
    }
    for i in 0..two.len() {
        for j in 0..=i {
            plus(&mut z, sum(two[i], two[j]), 1);
        }
    }
    assert_eq!(z.values().sum::<i64>(), 1144);
    let c = prod(&f, &z);
    let b = prod(&f, &b);
    let mut totals = [0; 6];
    for l in include_str!("c1_lines.log")
        .lines()
        .filter(|l| l.starts_with("pencil 6 "))
    {
        let a = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|t| !t.is_empty())
            .map(|t| t.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let w: W = std::array::from_fn(|i| a[i + 1] as i32);
        let target = b.get(&w).copied().unwrap_or(0);
        let prior = c.get(&w).copied().unwrap_or(0);
        let m = y[&w];
        let k = a[6];
        let r = a[7];
        let short = k - r;
        let lo = (m - target - prior).max(0);
        assert!(k >= m - prior && short >= lo && r <= target);
        totals[0] += lo;
        totals[1] += short;
        totals[2] += (k != m - prior) as i64;
        if short > 0 {
            println!("{w:?} m {m} 1144 {prior} 4224 {target} k {k} short {short} lo {lo}");
        }
    }
    println!("totals {totals:?}");
}
