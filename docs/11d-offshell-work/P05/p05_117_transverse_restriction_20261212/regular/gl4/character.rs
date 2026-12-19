use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i64>;
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn sub(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] - b[j])
}
fn orbit(a: W, signs: bool) -> Vec<(W, i64)> {
    let mut v = vec![];
    for i in 0..256usize {
        let m: Vec<_> = (0..4).map(|k| i >> (k * 2) & 3).collect();
        if (0..4).any(|j| m[..j].contains(&m[j])) {
            continue;
        }
        let inv = (0..4)
            .map(|j| m[..j].iter().filter(|&&x| x > m[j]).count())
            .sum::<usize>();
        for b in 0usize..if signs { 16 } else { 1 } {
            v.push((
                std::array::from_fn(|k| a[m[k]] * if b >> k & 1 != 0 { -1 } else { 1 }),
                if (inv + b.count_ones() as usize) % 2 == 0 {
                    1
                } else {
                    -1
                },
            ));
        }
    }
    v
}
const R: W = [7, 5, 3, 1];
fn dim(a: W) -> i64 {
    let num = |x: W| {
        let mut d: i128 = 1;
        for i in 0..4 {
            d *= x[i] as i128;
            for j in i + 1..4 {
                d *= (x[i] * x[i] - x[j] * x[j]) as i128;
            }
        }
        d
    };
    assert_eq!(num(plus(a, R)) % num(R), 0);
    (num(plus(a, R)) / num(R)) as i64
}
fn main() {
    let mut x = Ch::new();
    for s in 0..16 {
        for j in 0..4 {
            for d in [-2, 2] {
                *x.entry(std::array::from_fn(|k| {
                    (if s >> k & 1 != 0 { 1 } else { -1 }) + if k == j { d } else { 0 }
                }))
                .or_default() += 1;
            }
        }
    }
    assert_eq!(x.values().sum::<i64>(), 128);
    let mut end = Ch::new();
    for (&a, c) in &x {
        for (&b, d) in &x {
            *end.entry(sub(a, b)).or_default() += c * d;
        }
    }
    let mut types = Ch::new();
    for (w, s) in orbit(R, true) {
        for (&m, n) in &end {
            let u = plus(m, w);
            if u[0] > u[1] && u[1] > u[2] && u[2] > u[3] && u[3] > 0 {
                *types.entry(sub(u, R)).or_default() += s * n;
            }
        }
    }
    types.retain(|_, n| *n != 0);
    let mut sum = 0;
    for (&u, &n) in &types {
        assert!(n > 0 && u.iter().all(|k| k % 2 == 0));
        sum += n * dim(u);
        let gens: W = std::array::from_fn(|i| (u[i] - if i < 3 { u[i + 1] } else { 0 }) / 2);
        assert!(gens.iter().all(|k| *k >= 0));
        println!(
            "weight2={u:?} mult={n} dim={} wedge_generators={gens:?}",
            dim(u)
        );
    }
    let a = [3, 1, -1, -3];
    let fixed = orbit(a, false)
        .iter()
        .map(|&(w, s)| s * end.get(&sub(a, w)).copied().unwrap_or(0))
        .sum::<i64>();
    println!(
        "types={} copies={} dimension={sum} GL4-fixed={fixed}",
        types.len(),
        types.values().sum::<i64>()
    );
    assert_eq!(sum, 16384);
    assert_eq!(fixed, 22);
    assert_eq!(types[&[0; 4]], 1);
}
