mod test {
    include!("ten_sparse.rs");
    fn p(w: W) -> i128 {
        (0..5)
            .map(|i| i128::from(w[i] + 8 - 2 * i as i64))
            .product()
    }
    fn branch(w: W, u: W) -> bool {
        w[0] % 2 == u[0] % 2 && (0..5).all(|i| w[i] >= u[i] && (i == 4 || u[i] >= w[i + 1]))
    }
    fn near(a: W, b: W) -> bool {
        (0..5).map(|i| (a[i] - b[i]).abs()).sum::<i64>() == 2
    }
    fn gcd(a: i64, b: i64) -> i64 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    pub fn run() {
        let mut a = data();
        for s in include_str!("ten_integer.log").lines().skip(1) {
            let z = nums(s);
            let i = a.keys.binary_search(&label(&z)).unwrap();
            for e in z[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let m = NAMES.map(|w| a.rows[&w]);
        let all = constraints(&a);
        let bank = include_str!("ten_axes.log")
            .lines()
            .map(|s| {
                let n = nums(s);
                (
                    label(&n),
                    n[5..]
                        .chunks(3)
                        .map(|e| (e[0] as usize, e[1], e[2]))
                        .collect::<Vec<_>>(),
                )
            })
            .collect::<M<_, _>>();
        let mut total = [0; 6];
        for s in [[7, 1, 0], [7, 3, 1], [9, 8, 7], [27, 7, 1], [28, 27, 8]] {
            let tests = all
                .iter()
                .filter(|v| s.iter().any(|&i| v[i] < 0))
                .collect::<Vec<_>>();
            let mut cnt = [0; 6];
            let mut examples = M::<usize, String>::new();
            let mut ok = vec![];
            let mut mono = Set::new();
            let mut axes = vec![];
            for (&u, t) in &bank {
                let mut eig = M::<i64, [i64; 3]>::new();
                for &(k, e, n) in t {
                    if let Some(i) = s.iter().position(|&x| x == k) {
                        eig.entry(e).or_default()[i] += n;
                    }
                }
                if eig.is_empty() {
                    continue;
                }
                let parents = a
                    .rows
                    .iter()
                    .filter(|(w, v)| branch(**w, u) && s.iter().any(|&i| v[i] > 0))
                    .map(|(&w, _)| w)
                    .collect::<Vec<_>>();
                if eig.len() == 1 {
                    mono.extend(parents.iter().copied());
                }
                axes.push((u, eig, parents));
            }
            for x in 1..=a.cap[s[0]] {
                for y in 1..=a.cap[s[1]] {
                    for z in 1..=a.cap[s[2]] {
                        let b = [x, y, z];
                        let read = |v: &Row| v[s[0]] * x + v[s[1]] * y + v[s[2]] * z;
                        if tests.iter().any(|v| read(v) < 0) {
                            continue;
                        }
                        let h = m.map(|v| read(&v));
                        if h[8].max(h[9]) < 2 {
                            continue;
                        }
                        cnt[0] += 1;
                        if a.pf
                            .iter()
                            .any(|(w, t)| read(t) != 0 && read(&a.rows[w]) == 0)
                        {
                            continue;
                        }
                        cnt[1] += 1;
                        let l = read(&a.cost);
                        if h[6] == h[0] && h[1] == 0 && l != 11 * h[0] {
                            continue;
                        }
                        if h[6] == h[1]
                            && h[0] + h[2] + h[5] == 0
                            && (l != -9 * h[1] || h[3] < h[1] || h[3] + h[4] < 3 * h[1])
                        {
                            continue;
                        }
                        cnt[2] += 1;
                        let mut fail = None;
                        for (u, eig, parents) in &axes {
                            let es: Vec<_> = eig
                                .iter()
                                .map(|(&e, r)| (e, r[0] * x + r[1] * y + r[2] * z))
                                .collect();
                            let scale = if u[0] % 2 == 1 {
                                1581170716125i128
                            } else {
                                16605388800i128
                            };
                            let mut blocks = vec![];
                            for w in parents {
                                let n = read(&a.rows[w]);
                                if n == 0 {
                                    continue;
                                }
                                let tr = p(*u) * i128::from(a.pf.get(w).map_or(0, |v| read(v)));
                                blocks.push((*w, n, tr));
                            }
                            assert_eq!(
                                blocks.iter().map(|q| q.1).sum::<i64>(),
                                es.iter().map(|e| e.1).sum::<i64>()
                            );
                            assert_eq!(
                                blocks.iter().map(|q| q.2).sum::<i128>(),
                                scale * i128::from(es.iter().map(|e| e.1 * e.0).sum::<i64>())
                            );
                            let zero = blocks.iter().all(|(w, n, _)| *n == 1 || mono.contains(w));
                            if es.len() > 2 && !zero {
                                continue;
                            }
                            while let Some(v) = blocks.pop() {
                                let mut sub = vec![v];
                                if es.len() != 1 {
                                    let mut j = 0;
                                    while j < sub.len() {
                                        let mut i = 0;
                                        while i < blocks.len() {
                                            if near(sub[j].0, blocks[i].0) {
                                                sub.push(blocks.swap_remove(i));
                                            } else {
                                                i += 1;
                                            }
                                        }
                                        j += 1;
                                    }
                                }
                                let n = sub.iter().map(|q| q.1).sum::<i64>();
                                let tr = sub.iter().map(|q| q.2).sum::<i128>();
                                let lo = es[0].0;
                                let hi = es.last().unwrap().0;
                                let g = es.iter().map(|v| v.0 - lo).fold(0, gcd);
                                if tr < scale * i128::from(lo * n)
                                    || tr > scale * i128::from(hi * n)
                                    || (g > 0
                                        && (tr - scale * i128::from(lo * n))
                                            % (scale * i128::from(g))
                                            != 0)
                                {
                                    let kind = es.len().min(3);
                                    examples
                                        .entry(kind)
                                        .or_insert_with(|| format!("{b:?} {u:?} {es:?} {sub:?}"));
                                    fail = Some(kind);
                                    break;
                                }
                            }
                            if fail.is_some() {
                                break;
                            }
                        }
                        if fail == Some(1) {
                            continue;
                        }
                        cnt[3] += 1;
                        if fail == Some(2) {
                            continue;
                        }
                        cnt[4] += 1;
                        if fail.is_some() {
                            continue;
                        }
                        cnt[5] += 1;
                        ok.push(b);
                    }
                }
            }
            for i in 0..6 {
                total[i] += cnt[i];
            }
            println!(
                "list {s:?} stages {cnt:?} mono {} examples {examples:?}",
                mono.len()
            );
            println!("pass {ok:?}");
        }
        println!("total {total:?}");
    }
}
fn main() {
    test::run();
}
