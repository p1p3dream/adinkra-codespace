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
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    let read = |s: &str| std::fs::read_to_string(s).unwrap();
    let ints = |s: &str| {
        s.split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<i32>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut tested = vec![];
    for i in 0..=2 {
        for j in 0..=1 {
            for k in 0..=1 {
                if i + j + k != 0 {
                    tested.push((format!("{}{}{}", i, j, k), vec![i, j, k]));
                }
            }
        }
    }
    for (name, vars) in [("tiny", vec![[0; 5], [4, 4, 4, 0, 0], [6, 2, 2, 2, 0]])] {
        println!("{name} {} types {vars:?}", vars.len());
        let mut rows = M::new();
        let mut outputs = vec![];
        for (i, &w) in vars.iter().enumerate() {
            let mut b = Ch::from([(w, 1)]);
            if w[4] != 0 {
                let mut z = w;
                z[4] *= -1;
                b.insert(z, 1);
            }
            let x = prod(&b, &f0);
            let mut y = x.clone();
            while let Some((&k, &n)) = y.last_key_value() {
                if n == 0 {
                    y.remove(&k);
                    continue;
                }
                assert!(k[4] >= 0);
                if ![[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&k) {
                    rows.entry(k).or_insert(vec![0; vars.len()])[i] = n;
                }
                for a in (k[1]..=k[0]).step_by(2) {
                    for b in (k[2]..=k[1]).step_by(2) {
                        for c in (k[3]..=k[2]).step_by(2) {
                            for d in (k[4]..=k[3]).step_by(2) {
                                for e in (-k[4]..=k[4]).step_by(2) {
                                    plus(&mut y, [a, b, c, d, e], -n);
                                }
                            }
                        }
                    }
                }
            }
            outputs.push(x);
        }
        for (label, c) in &tested {
            let mut v: Vec<_> = rows
                .iter()
                .map(|(u, y)| {
                    (
                        y.iter().zip(c.iter()).map(|(a, b)| a * b).sum::<i64>(),
                        u,
                        y,
                    )
                })
                .collect();
            v.sort();
            println!("{label} {:?}", v[0]);
        }
        for (u, y) in rows {
            if y.iter().all(|x| *x <= 0) && y.iter().any(|x| *x < 0) {
                println!("test {u:?} {y:?}");
            }
        }
    }
}
