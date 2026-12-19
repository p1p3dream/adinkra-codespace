include!("ten_m5core.rs");
fn main() {
    let mut counts = BTreeMap::new();
    for (line, pure, r) in spaces() {
        let (maps, aut, _, _, roots) = sym(&r);
        let k = kernel(&r);
        if roots.is_empty() {
            continue;
        }
        for (axis, base) in roots.iter() {
            let ix = indices(&r, &support(&r));
            let mut ans = None;
            let mut level = 0;
            'outer: for (p, n) in [
                (7, 7),
                (5, 5),
                (3, 3),
                (3, 9),
                (11, 11),
                (5, 25),
                (7, 49),
                (3, 27),
            ] {
                let lev = if ix.iter().all(|d| d % p != 0) {
                    if aut as i64 % p != 0 {
                        3
                    } else {
                        2
                    }
                } else {
                    1
                };
                if lev <= level {
                    continue;
                }
                let mut buckets = BTreeMap::new();
                for m in points(&r, p, n) {
                    let y = signed(m);
                    if y.windows(2).all(|a| a[0] != a[1]) {
                        continue;
                    }
                    buckets.entry(y).or_insert_with(Vec::new).push(m);
                }
                for (y, ms) in buckets {
                    for i in 1..5 {
                        if y[i] == 0 || y[i - 1] != y[i] || i < 4 && y[i + 1] == y[i] {
                            continue;
                        }
                        let l = y[i];
                        let q = y.iter().filter(|&&x| x == l).count();
                        let a: Vec<_> = ms.iter().map(|&m| circuit(&k, m, l)).collect();
                        let h = a.iter().map(|x| x.0).min().unwrap();
                        if h >= q || a.iter().any(|&(d, c)| d == h && c == 0) {
                            continue;
                        }
                        let good: R = ms
                            .iter()
                            .zip(a)
                            .filter(|(_, (d, c))| *d == h && *c == 2)
                            .map(|(&m, _)| m)
                            .collect();
                        if good.len() as i64 % p == 0
                            || !good
                                .iter()
                                .all(|&a| maps.iter().any(|&s| mv(s, good[0]) == a))
                        {
                            continue;
                        }
                        let m = good[0];
                        if (0..5).any(|i| m[i].abs() == l && axis[i] != 0) {
                            continue;
                        }
                        let mut mat = r.clone();
                        for i in 0..5 {
                            if m[i].abs() == l {
                                mat = push(&mat, unit(i))
                            }
                        }
                        if (0..5).any(|i| m[i] == 0 && push(&mat, unit(i)) == mat) {
                            continue;
                        }
                        let dm = dot(m, *axis);
                        let g = dot(*axis, *axis);
                        assert_eq!(2 * dm % g, 0);
                        let refl = std::array::from_fn(|i| red(m[i] - 2 * dm / g * axis[i], n));
                        if !good
                            .iter()
                            .all(|&a| a == m || a == refl || a == refl.map(|x| -x))
                        {
                            continue;
                        }
                        ans = Some((n, l, q, h, ms.len(), good.len(), good[0]));
                        level = lev;
                        if lev == 3 {
                            break 'outer;
                        }
                    }
                }
            }
            let tier = if level == 3 && roots.len() == 1 {
                4
            } else {
                level
            };
            println!(
                "L{line} b{} k{} aut{aut} ref{} {axis:?} ix{ix:?} tier{tier} {ans:?}",
                pure as usize,
                k.len(),
                roots.len()
            );
            *counts.entry((k.len(), tier, pure)).or_insert(0) += 1
        }
    }
    println!("{counts:?}")
}
