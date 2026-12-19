#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn price(w: W) -> i64 {
        dim(w, D) * if w[4] != 0 { 2 } else { 1 }
    }
    fn types(w: W, start: usize, cap: i64, m: &mut Vec<W>) {
        if price(w) > cap {
            return;
        }
        m.push(w);
        for i in start..5 {
            let mut x = w;
            if i < 4 {
                for t in &mut x[..=i] {
                    *t += 2
                }
            } else {
                for t in &mut x {
                    *t += 1
                }
            }
            types(x, i, cap, m)
        }
    }
    fn search(
        cols: &[Vec<i64>],
        prices: &[i64],
        cur: &mut Vec<i64>,
        take: &mut [i64],
        allow: &mut [bool],
        total: i64,
        best: &mut i64,
        visited: &mut u64,
    ) {
        *visited += 1;
        if total >= *best {
            return;
        }
        let mut branch = None;
        let mut metric = (usize::MAX, 0i64);
        for (row, &c) in cur.iter().enumerate() {
            if c >= 0 {
                continue;
            }
            let mut count = 0;
            let mut rate = 0;
            let mut cost = 1;
            for (i, col) in cols.iter().enumerate() {
                let x = col[row];
                if x <= 0 || !allow[i] || prices[i] + total >= *best {
                    continue;
                }
                count += 1;
                if rate * prices[i] < x * cost {
                    rate = x;
                    cost = prices[i]
                }
            }
            if count == 0 || (-c) * cost >= (*best - total) * rate {
                return;
            }
            let val = (count, c * cost / rate);
            if val < metric {
                metric = val;
                branch = Some(row)
            }
        }
        let Some(j) = branch else {
            println!("candidate right size {total}, {take:?}");
            *best = total;
            return;
        };
        let mut skipped = Vec::new();
        for (i, col) in cols.iter().enumerate() {
            if col[j] <= 0 || !allow[i] || prices[i] + total >= *best {
                continue;
            }
            for (a, b) in cur.iter_mut().zip(col) {
                *a += b
            }
            take[i] += 1;
            search(
                cols,
                prices,
                cur,
                take,
                allow,
                total + prices[i],
                best,
                visited,
            );
            take[i] -= 1;
            for (a, b) in cur.iter_mut().zip(col) {
                *a -= b
            }
            allow[i] = false;
            skipped.push(i)
        }
        for i in skipped {
            allow[i] = true
        }
    }
    pub fn run() {
        let cap: i64 = std::env::args().nth(1).unwrap().parse().unwrap();
        let mut labels = vec![];
        types([0; 5], 0, cap, &mut labels);
        labels.sort_by_key(|&w| (price(w), w));
        let mut ch = C::new();
        bump(&mut ch, [0; 5], 1);
        for mask in (0u32..32).filter(|i| i.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16 - 1);
            for (v, m) in ch.clone() {
                bump(&mut ch, add(w, v), m)
            }
        }
        for j in 0..5 {
            let a = std::mem::take(&mut ch);
            for (w, m) in a {
                for s in [-1, 1] {
                    let mut x = w;
                    x[j] += s;
                    bump(&mut ch, x, m * s as i64)
                }
            }
            ch.retain(|_, m| *m != 0);
        }
        let mut tags = std::collections::BTreeSet::new();
        let mut deficit = C::new();
        // field - old parameter + reducibility - scalar
        for (w, k) in [
            ([4, 0, 0, 0, 0], 1),
            ([2, 2, 2, 0, 0], 1),
            ([3, 1, 1, 1, 1], 1),
            ([2, 2, 0, 0, 0], -1),
        ] {
            bump(&mut deficit, w, k);
            tags.insert(w);
        }
        let mut ls = vec![];
        for (i, &w) in labels.iter().enumerate() {
            let mut a = C::new();
            for sign in [1, -1] {
                if w[4] == 0 && sign < 0 {
                    continue;
                }
                let mut y = w;
                y[4] *= sign;
                for (&v, &m) in &ch {
                    if let Some((b, k)) = fold(add(add(y, D), v)) {
                        bump(&mut a, b, m * k)
                    }
                }
            }
            a.retain(|_, m| *m != 0);
            assert_eq!(
                a.iter().map(|(&v, &k)| dim(v, B) * k).sum::<i64>(),
                price(w) * 65536
            );
            for (&v, &k) in &a {
                if k < 0 {
                    tags.insert(v);
                }
            }
            println!("{i} {w:?} {}", price(w));
            ls.push(a);
        }
        let mut cnt = 0;
        for l in include_str!("next.log")
            .lines()
            .chain(include_str!("more.log").lines())
            .filter(|l| l.starts_with("passes ["))
        {
            let ns = l
                .split('[')
                .nth(1)
                .unwrap()
                .split(']')
                .next()
                .unwrap()
                .split(", ")
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(ns.len(), labels.len());
            let mut a = C::new();
            let mut mass = 0;
            for (i, &n) in ns.iter().enumerate() {
                mass += n * price(labels[i]);
                for (&v, &k) in &ls[i] {
                    bump(&mut a, v, n * k)
                }
            }
            for (&v, &k) in &deficit {
                bump(&mut a, v, -k)
            }
            a.retain(|_, k| *k != 0);
            assert!(a.values().all(|&n| n > 0));
            assert_eq!(
                a.iter().map(|(&w, &k)| k * dim(w, B)).sum::<i64>(),
                65536 * mass - 495
            );
            let max = a.keys().map(|w| w[0]).max().unwrap();
            let mult = |w: W| a.get(&w).copied().unwrap_or(0);
            let slots = [[0; 5], [1; 5], [3, 1, 1, 1, 1], [2, 2, 2, 0, 0], [2; 5]].map(mult);
            println!("mass {mass} max {max} slots (1,32,320,165,462) {slots:?}");
            if mass <= 440 {
                assert!(max >= 11);
                assert_eq!(slots[2..], [0; 3]);
            }
            if mass == 441 {
                for y in [[3, 1, 1, 1, 1], [2, 2, 2, 0, 0]] {
                    if mult(y) == 0 {
                        continue;
                    }
                    let mut image = vec![];
                    for mask in 0u32..32 {
                        let x = add(y, std::array::from_fn(|i| 2 * ((mask >> i) & 1) as i16 - 1));
                        if x[4] >= 0 && x.windows(2).all(|z| z[0] >= z[1]) {
                            image.push((dim(x, B), mult(x), x));
                        }
                    }
                    assert_eq!(image.iter().map(|z| z.0).sum::<i64>(), 32 * dim(y, B));
                    println!(
                        "spin times {} (dim,copies in A,weight) {image:?}",
                        dim(y, B)
                    );
                }
                println!(
                    "top {:?}",
                    a.iter().filter(|(w, _)| w[0] == max).collect::<Vec<_>>()
                );
            }
            cnt += 1;
        }
        assert_eq!(cnt, 35);
    }
}
fn main() {
    calc::run()
}
