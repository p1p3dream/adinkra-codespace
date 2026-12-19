mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }
    // Count the full interval and compare to the number of matching keys, without constructing the branch list.
    fn price(a: &Table, i: usize) -> i64 {
        let w = a.keys[i];
        let d = [w[1], w[2], w[3], w[4], w[0] % 2];
        let cnt = d.windows(2).map(|z| 1 + (z[0] - z[1]) / 2).product::<i64>();
        let mut hit = 0;
        let mut pr = 0;
        for &q in &a.keys {
            if q[0] == w[0] && (1..=4).all(|j| d[j] <= q[j] && q[j] <= d[j - 1]) {
                hit += 1;
                pr += dim(q);
            }
        }
        if cnt == hit {
            pr
        } else {
            i64::MAX / 3
        }
    }
    pub fn run() {
        let a = data();
        let cost = |i: usize| dim(a.keys[i]);
        let mut types = M::new();
        for d in 0..=5 {
            for c in 1 + d..=22 {
                let p = (d + 1) * cost(104) + cost(105) + c * cost(77) + cost(78);
                if p >= 65537 {
                    continue;
                }
                let mut x = [0; N];
                x[104] = d + 1;
                x[105] = 1;
                x[77] = c;
                x[78] = 1;
                let mut q = vec![(p, x)];
                for i in 42..77 {
                    let mut t = 0;
                    while t < q.len() {
                        let (p, mut x) = q[t];
                        t += 1;
                        let u = p + cost(i);
                        if u < 65537 {
                            x[i] += 1;
                            q.push((u, x));
                        }
                    }
                }
                for (p, x) in q {
                    let row = |w| a.rows[&w].iter().zip(x).map(|(a, b)| a * b).sum::<i64>();
                    let s = row([15, 1, 1, 1, 1]);
                    let z = row([15, 3, 1, 1, 1]);
                    assert_eq!((s, z), (c + d, 2));
                    let g2 = row([14, 2, 2, 0, 0]) + 1;
                    let g3 = row([14, 2, 2, 2, 0]);
                    let h2 = row([14, 4, 2, 0, 0]);
                    let h3 = row([14, 4, 2, 2, 0]);
                    assert_eq!(h3, 2);
                    let case = if g2 + g3 + h2 + h3 < 2 * s + 4 * z {
                        0
                    } else if h2 < 3 {
                        1
                    } else {
                        assert_eq!((c, d, s, x[44], x[48]), (1, 0, 1, 1, 1));
                        2
                    };
                    let t = types.entry(case).or_insert((0, p));
                    t.0 += 1;
                    t.1 = t.1.min(p);
                }
            }
        }
        println!("vector outcomes {types:?}");
        // Scalar c2 and pure spinor prices, before the height-13 credit.
        for (c, d, gmin) in [(1, 0, 2), (1, 1, 3), (2, 1, 5)] {
            let mut x = [0; N];
            x[77] = c;
            x[104] = d;
            let mut q = vec![(cost(77) * c + cost(104) * d, x)];
            for i in 42..77 {
                if [2, 3].iter().all(|&j| {
                    let mut w = [14, 0, 0, 0, 0];
                    w[1..=j].fill(2);
                    a.rows[&w][i] == 0
                }) {
                    continue;
                }
                let mut t = 0;
                while t < q.len() {
                    let (p, mut x) = q[t];
                    t += 1;
                    let u = p + cost(i);
                    if u < 65537 {
                        x[i] += 1;
                        q.push((u, x));
                    }
                }
            }
            let mut b = i64::MAX;
            for (p, x) in q {
                let row = |w| a.rows[&w].iter().zip(x).map(|(a, b)| a * b).sum::<i64>();
                if row([14, 2, 2, 0, 0]) >= gmin && row([14, 2, 2, 2, 0]) >= gmin {
                    b = b.min(p)
                }
            }
            println!(
                "c={c} d={d} grade price {b} total {}",
                b + if c == 2 { 35200 } else { 24992 }
            );
        }
    }
}
fn main() {
    audit::run()
}
