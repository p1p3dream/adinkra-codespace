#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
type R = [i64; 9];
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn triangular(rows: impl Iterator<Item = R>) -> Fmap<usize, R> {
    let mut p = Fmap::<usize, R>::new();
    for mut r in rows {
        for (&i, b) in &p {
            let (x, y) = (b[i], r[i]);
            if y == 0 {
                continue;
            }
            for j in 0..9 {
                r[j] = x * r[j] - y * b[j]
            }
            let g = r.into_iter().fold(0, gcd);
            if g != 0 {
                for t in &mut r {
                    *t /= g
                }
            }
        }
        if let Some(j) = r.iter().position(|x| *x != 0) {
            p.insert(j, r);
        }
    }
    p
}
fn main() {
    let gs = gamma();
    let mut values = vec![];
    for i in 0..8 {
        for t in 0..16 {
            let m = mul(gs[8], gs[i]);
            let mut maps: [[Form; 3]; 5] =
                std::array::from_fn(|_| std::array::from_fn(|_| Form::new()));
            let mut z = Form::new();
            for (a, b, c) in [(i, t, 1), (8, im(m, t), -sg(m, t))] {
                z.insert((16 * a + b) as u32, c);
                for mask in 0u32..512 {
                    let r = mask.count_ones() as usize;
                    if r > 4 {
                        continue;
                    }
                    let g = prod(&gs, mask);
                    if im(g, b) != 0 {
                        continue;
                    }
                    let h = sg(g, b) * c;
                    let f = &mut maps[r];
                    *f[0].entry((a as u32) * 512 + mask).or_default() += h;
                    let id = if mask >> a & 1 == 0 { 1 } else { 2 };
                    *f[id].entry(mask ^ (1 << a)).or_default() += h * sign(mask, a);
                }
            }
            values.push((z, maps))
        }
    }
    let mut rows = std::collections::BTreeSet::new();
    for (a, x) in &values {
        for (b, y) in &values {
            let mut r = [0; 9];
            r[8] = inner(a, b);
            for k in 1..=4 {
                let f = |j: usize| inner(&x[k][j], &y[k][j]);
                let (s, t) = (k as i64 + 1, 10 - k as i64);
                r[3 + k] = s * t * f(0) - t * f(1) - s * f(2);
                if k >= 2 {
                    r[k - 2] = f(2)
                }
                if k == 3 {
                    r[3] = f(1)
                }
            }
            rows.insert(r);
        }
    }
    let b = triangular(rows.iter().copied());
    println!("{} distinct rows, pivots {:?}", rows.len(), b);
    let mut masks = vec![];
    for s in 1..256u32 {
        let h =
            triangular(b.values().map(|v| {
                std::array::from_fn(|i| if i == 8 || s >> i & 1 == 1 { v[i] } else { 0 })
            }));
        if !h.contains_key(&8) && !masks.iter().any(|x| s & x == *x) {
            masks.push(s)
        }
    }
    println!("minimal supports, low grades then hooks: {}", masks.len());
    for &s in &masks {
        println!(
            "{} {}",
            (1..=4)
                .map(|k| if s >> (k - 1) & 1 == 1 {
                    char::from_digit(k, 10).unwrap()
                } else {
                    '.'
                })
                .collect::<String>(),
            (1..=4)
                .map(|k| if s >> (k + 3) & 1 == 1 {
                    char::from_digit(k, 10).unwrap()
                } else {
                    '.'
                })
                .collect::<String>()
        )
    }
}
