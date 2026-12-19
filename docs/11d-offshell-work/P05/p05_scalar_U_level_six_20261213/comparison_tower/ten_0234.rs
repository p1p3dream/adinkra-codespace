use std::collections::BTreeMap as M;
type R = Vec<i128>;
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn step(x: &mut R, i: usize, y: &R) {
    let t = x[i];
    if t == 0 {
        return;
    }
    for j in 0..x.len() {
        x[j] = x[j] * y[i] - t * y[j]
    }
    let d = x.iter().fold(0, |g, &a| gcd(g, a)).max(1);
    for a in x {
        *a /= d
    }
}
fn main() {
    for k in [0, 2, 3, 4] {
        let a = (1u32 << k) - 1;
        let mut ch = M::<(u32, u32), Vec<u32>>::new();
        for j in 0..512u32 {
            if [0, 2, 3, 4].contains(&j.count_ones())
                && [2, 3].contains(&((j ^ a).count_ones() % 4))
            {
                ch.entry((j.count_ones(), (a & j).count_ones()))
                    .or_default()
                    .push(j);
            }
        }
        let mut elim = M::<usize, R>::new();
        let n = ch.len();
        for b in (0..512u32).filter(|b| [0, 1, 4].contains(&b.count_ones())) {
            let mut v: R = ch
                .values()
                .map(|c| {
                    c.iter()
                        .map(|&j| {
                            let m = j ^ a;
                            (-1i128).pow(m.count_ones() * b.count_ones() - (m & b).count_ones())
                        })
                        .sum()
                })
                .collect();
            v.push(if b == 0 { 15 } else { -1 });
            for (&i, y) in &elim {
                step(&mut v, i, y)
            }
            if let Some(i) = v.iter().position(|&x| x != 0) {
                assert!(i < n);
                for y in elim.values_mut() {
                    step(y, i, &v)
                }
                elim.insert(i, v);
            }
        }
        println!(
            "grade {k} {:?} rank {}/{} {:?}",
            ch.keys(),
            elim.len(),
            n,
            elim
        );
        for r in 1..=k {
            let mut mat = vec![];
            for h in [2, 3, 4] {
                let mut row: R = ch
                    .iter()
                    .map(|(&(s, _), c)| {
                        if h != s {
                            0
                        } else {
                            c.iter()
                                .map(|&j| {
                                    (0..r)
                                        .map(|i| {
                                            ((j >> i) & 1) as i128 - ((j >> (k + i)) & 1) as i128
                                        })
                                        .product::<i128>()
                                })
                                .sum()
                        }
                    })
                    .collect();
                row.push(-i128::from(k == h));
                let mut den = 1;
                for (&i, y) in &elim {
                    let t = row[i];
                    for j in 0..=n {
                        row[j] = row[j] * y[i] - t * y[j]
                    }
                    den *= y[i];
                }
                let d = row.iter().fold(den, |g, &x| gcd(g, x));
                for x in &mut row {
                    *x /= d
                }
                mat.push((row, den / d))
            }
            println!("T{r} {mat:?}");
        }
    }
}
