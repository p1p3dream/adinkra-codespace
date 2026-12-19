include!("ten_m5core.rs");
fn main() {
    let mut counts = BTreeMap::new();
    for (line, pure, r) in spaces() {
        let (maps, aut, roots, _, _) = sym(&r);
        let k = kernel(&r);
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
                if m.contains(&0) {
                    continue;
                }
                let y = signed(m);
                if y.windows(2).all(|a| a[0] != a[1]) {
                    continue;
                }
                buckets.entry(y).or_insert_with(Vec::new).push(m);
            }
            for (y, ms) in buckets {
                for i in 1..5 {
                    if y[i - 1] != y[i] || i < 4 && y[i + 1] == y[i] {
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
                    ans = Some((n, l, q, h, ms.len(), good.len(), good[0]));
                    level = lev;
                    if lev == 3 {
                        break 'outer;
                    }
                }
            }
        }
        let tier = if level == 3 && roots == 0 { 4 } else { level };
        println!(
            "L{line} b{} k{} aut{aut} ref{roots} ix{ix:?} tier{tier} {ans:?}",
            pure as usize,
            k.len()
        );
        *counts.entry((k.len(), tier, pure)).or_insert(0) += 1
    }
    println!("{counts:?}")
}
