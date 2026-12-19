// Positive first-coordinate slice of the 32: the transverse Spin(9) spinor.
use std::collections::BTreeMap;
type W = [i16; 4];
type M = BTreeMap<W, i64>;
fn mult(c: &M, w: W) -> i64 {
    let rho = [7, 5, 3, 1];
    let mut out = 0;
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                for l in 0..4 {
                    let a = [i, j, k, l];
                    if (0..4).any(|r| a[..r].contains(&a[r])) {
                        continue;
                    }
                    let mut s = 1;
                    for p in 0..4 {
                        for q in 0..p {
                            if a[p] < a[q] {
                                s *= -1
                            }
                        }
                    }
                    for b in 0u32..16 {
                        let v = std::array::from_fn(|j| {
                            w[j] + rho[j] - rho[a[j]] * (1 - 2 * ((b >> j) & 1) as i16)
                        });
                        out += s * (-1i64).pow(b.count_ones()) * c.get(&v).copied().unwrap_or(0);
                    }
                }
            }
        }
    }
    out
}
fn main() {
    let mut e = vec![M::new(); 17];
    e[0].insert([0; 4], 1);
    for i in 0..16 {
        for k in (0..=i).rev() {
            for (w, n) in e[k].clone() {
                let v = std::array::from_fn(|j| w[j] + 1 - 2 * ((i >> j) & 1) as i16);
                *e[k + 1].entry(v).or_default() += n;
            }
        }
    }
    let mut list = vec![];
    for k in 0..=8 {
        let mut a = M::new();
        for (&w, &n) in &e[k] {
            for &v in e[1].keys() {
                let x = std::array::from_fn(|j| w[j] + v[j]);
                *a.entry(x).or_default() += n;
            }
        }
        let mut b = M::new();
        for &w in a
            .keys()
            .filter(|w| w[3] >= 0 && w.windows(2).all(|a| a[0] >= a[1]))
        {
            let n = mult(&a, w);
            assert!(n >= 0);
            if n > 0 {
                b.insert(w, n);
            }
        }
        list.push(b);
    }
    println!(
        "copies of 16 at top before constraints: {}",
        list[8][&[1; 4]]
    );
    for (k, line) in include_str!("shadow.log")
        .lines()
        .filter(|l| l.starts_with("r="))
        .enumerate()
    {
        let a: Vec<i64> = line
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(a[0], 3 + k as i64);
        let mut bad = 0;
        let mut types = 0;
        for (&w, &c) in &list[k] {
            let z = 2 * list[8 - k].get(&w).copied().unwrap_or(0);
            if z == 0 {
                continue;
            }
            assert!(w.iter().all(|&x| x <= 9));
            let tag = w.iter().fold(0i64, |t, &x| t * 10 + i64::from(x));
            let avail = a[1..]
                .chunks_exact(2)
                .find(|q| q[0] == tag)
                .map(|q| q[1])
                .unwrap_or(0);
            types += 1;
            if c.min(z) > avail {
                println!("possible bottleneck j={k}, weight={w:?}, target {c}, domain {z}, available {avail}");
                bad += 1;
            }
        }
        println!("j={k}, types={types}, tests needed={bad}");
    }
}
