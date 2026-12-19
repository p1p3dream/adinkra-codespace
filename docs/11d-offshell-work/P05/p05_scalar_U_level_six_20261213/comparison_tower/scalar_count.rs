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
fn main() {
    let f = load("one_flip.log");
    let mut x = load("pencil_exact.log");
    *x.entry([0; 5]).or_default() += 2;
    let r = [8, 6, 4, 2, 0];
    let mut a = [0; 6];
    // multiplicities of alternating vector powers, using full middle first.
    for m in 0usize..1024 {
        let j = m.count_ones() as usize;
        if j > 5 {
            continue;
        }
        for (v, n) in &f {
            let (w, s) = sort(
                std::array::from_fn(|i| {
                    r[i] + v[i] + 2 * (((m >> i) & 1) as i32 - ((m >> (5 + i)) & 1) as i32)
                }),
                false,
            );
            if s == 0 {
                continue;
            }
            let z = std::array::from_fn(|i| w[i] - r[i]);
            a[j] += n * s * x.get(&z).copied().unwrap_or(0);
        }
    }
    assert_eq!(a[5] % 2, 0);
    a[5] /= 2;
    let y = a[0] - a[1] + a[2] - a[3] + a[4] - a[5];
    println!("D5 vector powers through one middle half {a:?}; virtual B5 scalar {y}");
    assert_eq!(y, 13);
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
    let mut chi = 0;
    for n in (0..=22).step_by(2) {
        let mut row = vec![];
        for j in 0..=n {
            let mut mult = 0;
            for (w, m) in &c[(n - j).min(32 - (n - j))] {
                let (u, f) = sort(std::array::from_fn(|i| w[i] + j as i32 + rho[i]), true);
                if u == rho {
                    mult += f * m
                }
            }
            row.push(mult);
            chi += if j % 2 == 0 { mult } else { -mult };
        }
        if n <= 16 && n >= 2 {
            assert_eq!(row[2], 0)
        }
        println!("n={n}: {row:?}");
    }
    assert_eq!(chi, 0);
    println!(
        "Euler={chi}; H0=1 H1=0 H2=0 by degree bound, H3=2; required={}",
        y + 1 - 2
    );
}
