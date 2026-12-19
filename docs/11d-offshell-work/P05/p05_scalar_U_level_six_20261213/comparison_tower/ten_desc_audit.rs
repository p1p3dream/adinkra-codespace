// Second calculation: ordinary spinor subset counts, then subtract pairs.
// Price inventory from a separate half-spin branching table.
mod subset {
    include!("ten_primitive.rs");
    pub fn check() {
        let spin = (0..32)
            .map(|i| std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i128))
            .collect::<Vec<W>>();
        let e = powers(spin, true);
        let mut prev = vec![];
        for k in 4..=6 {
            let a = tensor(&chars(&[[0; 5]]), &sum(&[(1, &e[k]), (-1, &e[k - 2])]));
            let mut next = vec![];
            for (&w, &n) in &a {
                let q = cas(w);
                let ok = if k == 4 {
                    w != [4, 4, 0, 0, 0]
                } else {
                    let mean = 55 * (k as i128) + (k as i128 - 2) * q;
                    prev.iter().any(|&v: &W| {
                        (0..5).all(|i| (w[i] - v[i]).abs() == 1) && k as i128 * cas(v) <= mean
                    })
                };
                println!("{k} {w:?} dim={} n={n} cas={q} permitted={ok}", dim(w));
                if ok {
                    next.push(w);
                }
            }
            let min = next.iter().copied().map(cas).min().unwrap();
            assert_eq!(min, [168, 195, 240][k - 4]);
            prev = next;
        }
        for (k, c) in [(11, 195), (13, 135)] {
            assert!(330 * k * (k - 1) + 30 * (c - 55 * k) < 240 * k * (k - 1));
        }
        assert_eq!(dim([4, 4, 0, 0, 0]), 1144);
    }
}
include!("c1_layer.rs");
fn main() {
    subset::check();
    let x = Cap::from([
        ([0; 5], 2),
        ([2, 0, 0, 0, 0], 1),
        ([1; 5], 1),
        ([2, 2, 0, 0, 0], 1),
        ([2, 2, 2, 0, 0], 1),
        ([3, 1, 1, 1, 1], 1),
    ]);
    let a = prices()
        .1
        .iter()
        .map(|(&u, r)| {
            (
                u,
                x.iter()
                    .map(|(t, n)| r.get(t).copied().unwrap_or_default() * n)
                    .sum::<i64>(),
            )
        })
        .filter(|&(_, n)| n != 0)
        .collect::<Cap>();
    let b = include_str!("ten_need.log")
        .lines()
        .map(|l| {
            let v = nums(l);
            (w(&v), v[5])
        })
        .collect::<Cap>();
    assert_eq!(a, b);
    assert_eq!(a[&[4, 4, 0, 0, 0]], 1);
    println!("{} nonzero multiplicities agree, 1144 occurs once", a.len());
}
