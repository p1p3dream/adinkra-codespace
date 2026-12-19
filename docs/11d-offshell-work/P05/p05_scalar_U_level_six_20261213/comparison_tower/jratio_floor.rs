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
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let mut f = Ch::new();
    let mut a = include_str!("jratio_face.log")
        .lines()
        .nth(1)
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|x| x.parse::<i32>().unwrap())
        .collect::<Vec<_>>();
    for x in a.chunks_exact(6) {
        f.insert(x[..5].try_into().unwrap(), x[5] as i64);
    }
    let vars = f.keys().filter(|w| w[4] >= 0).copied().collect::<Vec<_>>();
    assert_eq!(vars.len(), 15);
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
            if true {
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
    let mut count = 0;
    let mut max = vec![0; vars.len()];
    for (i, w) in vars.iter().enumerate() {
        max[i] = f[w];
    }
    let mut all: Vec<_> = rows
        .iter()
        .map(|(w, v)| {
            (
                *w,
                v.iter()
                    .enumerate()
                    .filter_map(|(i, &n)| (n != 0).then_some((i, n)))
                    .collect::<Vec<_>>(),
            )
        })
        .collect();
    all.sort_by_key(|(_, v)| v.len());
    let mut prices = vec![0; vars.len()];
    let tor = |w: W| i64::from([[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&w));
    for (w, l) in &all {
        let c = tor(*w) + l.iter().map(|&(k, n)| max[k] * n).sum::<i64>();
        if c < 0 {
            println!("at upper {w:?} {c} terms {l:?}");
        }
    }
    let cases = max.iter().map(|x| x + 1).product::<i64>();
    for i in 1..cases {
        let mut j = i;
        for t in 0..max.len() {
            prices[t] = j % (max[t] + 1);
            j /= max[t] + 1;
        }
        if all
            .iter()
            .all(|(w, l)| tor(*w) + l.iter().map(|&(k, n)| prices[k] * n).sum::<i64>() >= 0)
        {
            count += 1;
            println!("possible {prices:?}");
        }
    }
    println!(
        "types {vars:?} max {max:?} possibilities {count} of {} rows {}",
        cases - 1,
        rows.len()
    );
}
