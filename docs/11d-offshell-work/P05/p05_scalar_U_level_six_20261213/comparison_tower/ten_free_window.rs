mod four {
    include!("ten_sparse.rs");
    fn pf(w: W) -> i128 {
        (0..5).map(|i| (w[i] + 8 - 2 * i as i64) as i128).product()
    }
    fn below(w: W, u: W) -> bool {
        w[0] % 2 == u[0] % 2 && (0..5).all(|i| w[i] >= u[i] && (i == 4 || u[i] >= w[i + 1]))
    }
    fn scale(w: W) -> i128 {
        if w[0] % 2 == 1 {
            1581170716125
        } else {
            16605388800
        }
    }
    fn dim(x: W) -> i64 {
        let r = [8i128, 6, 4, 2, 0];
        let y: [i128; 5] = std::array::from_fn(|j| r[j] + x[j] as i128);
        let f = |a: [i128; 5]| {
            let mut d = 1;
            for j in 0..5 {
                for i in 0..j {
                    d *= a[i] * a[i] - a[j] * a[j]
                }
            }
            d
        };
        let den = f(r);
        let num = f(y);
        assert_eq!(num % den, 0);
        (num / den) as i64 * if x[4] == 0 { 1 } else { 2 }
    }
    const END: i64 = 1120;
    fn walk(
        ids: &[usize],
        price: &Row,
        cap: &Row,
        x: &mut Row,
        d: i64,
        leaf: &mut impl FnMut(&Row, i64),
    ) {
        if let Some((&k, tail)) = ids.split_first() {
            for j in 0..=cap[k].min((END - d) / price[k]) {
                x[k] = j;
                walk(tail, price, cap, x, d + j * price[k], leaf)
            }
            x[k] = 0;
        } else if d >= 661 {
            leaf(x, d)
        }
    }
    pub fn go() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let i = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let mut spec = M::<W, Vec<Vec<(i64, i64)>>>::new();
        for line in include_str!("ten_spectra.log")
            .lines()
            .chain(include_str!("ten_axes.log").lines())
        {
            let v = nums(line);
            let b = spec.entry(label(&v)).or_insert_with(|| vec![vec![]; N]);
            for e in v[5..].chunks(3) {
                b[e[0] as usize].push((e[1], e[2]));
            }
        }
        let parents: M<_, _> = spec
            .keys()
            .map(|&u| {
                (
                    u,
                    a.rows
                        .keys()
                        .copied()
                        .filter(|&w| below(w, u))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        let price: Row = std::array::from_fn(|i| dim(a.keys[i]));
        let ids: Vec<_> = (0..N).filter(|&i| price[i] <= END).collect();
        println!(
            "allowed {:?}",
            ids.iter().map(|&i| (i, price[i])).collect::<Vec<_>>()
        );
        let mut rules = constraints(&a);
        for q in include_str!("ten_global_cuts.log")
            .lines()
            .filter(|s| s.starts_with("price "))
        {
            rules.push(nums(q).try_into().unwrap())
        }
        rules.retain(|v| ids.iter().any(|&k| v[k] < 0));
        let mut tally = [0; 8];
        let mut left = vec![];
        walk(&ids, &price, &a.cap, &mut [0; N], 0, &mut |x, d| {
            tally[0] += 1;
            let nz = ids
                .iter()
                .copied()
                .filter(|&k| x[k] > 0)
                .collect::<Vec<_>>();
            if nz.len() < 5 {
                return;
            }
            tally[1] += 1;
            let n = a.keys[*nz.last().unwrap()][0];
            if !nz.iter().any(|&k| a.keys[k][0] == n - 1) {
                return;
            }
            if n == 3 && x[5] + x[6] < x[7] {
                return;
            }
            if n == 4
                && (x[13] < x[17] + x[14] || x[12] - x[13] + x[14] > x[7] + x[13] - x[14] - x[17])
            {
                return;
            }
            tally[2] += 1;
            let apply = |r: &Row| nz.iter().map(|&k| r[k] * x[k]).sum::<i64>();
            if rules.iter().any(|v| apply(v) < 0) {
                return;
            }
            let m = NAMES.map(|u| apply(&a.rows[&u]));
            if m[8] + m[9] == 0 {
                return;
            }
            tally[3] += 1;
            if a.pf
                .iter()
                .any(|(u, v)| apply(&a.rows[u]) == 0 && apply(v) != 0)
            {
                return;
            }
            if m[1] == 0 && m[6] == m[0] && apply(&a.cost) != 11 * m[0] {
                return;
            }
            if m[0] + m[2] + m[5] == 0
                && m[6] == m[1]
                && (apply(&a.cost) != -9 * m[1] || m[3] < m[1] || m[3] + m[4] < 3 * m[1])
            {
                return;
            }
            tally[4] += 1;
            let mut axes = M::new();
            let mut fixed = vec![];
            for (&u, v) in &spec {
                let mut e = M::<i64, i64>::new();
                for &i in &nz {
                    for &(j, t) in &v[i] {
                        *e.entry(j).or_default() += t * x[i]
                    }
                }
                if e.is_empty() {
                    continue;
                }
                if e.len() == 1 {
                    let k = *e.keys().next().unwrap() as i128;
                    for &w in &parents[&u] {
                        let m = apply(&a.rows[&w]);
                        if m == 0 {
                            continue;
                        }
                        let g = a.pf.get(&w).map_or(0, apply) as i128;
                        if g * pf(u) != scale(w) * k * m as i128 {
                            return;
                        }
                        if pf(u) != 0 {
                            fixed.push((w, u, k, m))
                        }
                    }
                }
                axes.insert(u, e);
            }
            tally[5] += 1;
            for &(w, u, k, m) in &fixed {
                for (&v, e) in &axes {
                    if !below(w, v) {
                        continue;
                    }
                    let total = e.values().sum::<i64>();
                    for (&j, &r) in e {
                        if total - r < m && j as i128 * pf(u) != k * pf(v) {
                            return;
                        }
                    }
                }
            }
            tally[6] += 1;
            left.push((d, nz.iter().map(|&k| (k, x[k])).collect::<Vec<_>>(), m));
        });
        left.sort();
        println!("counts {tally:?}");
        for (d, v, m) in left {
            println!("{d} {v:?} {m:?}")
        }
    }
}
fn main() {
    four::go()
}
