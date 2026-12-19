mod cert {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn prices(a: &Table, id: [usize; 7]) -> Vec<P> {
        let m = a.keys[id[0]][0] + 8;
        let mut rr = vec![];
        for i in id {
            let at = |mut w: W| {
                w[0] += m;
                a.rows.get(&w).map_or(0, |x| i128::from(x[i]))
            };
            let s = at([0, 1, 1, 1, 1]);
            let z = at([0, 3, 1, 1, 1]);
            let w = at([0, 3, 3, 1, 1]);
            let q = at([0, 3, 3, 3, 1]);
            let r = at([0, 3, 3, 3, 3]);
            let [g0, g1, g2, g3, g4] = [
                [-1, 0, 0, 0, 0],
                [-1, 2, 0, 0, 0],
                [-1, 2, 2, 0, 0],
                [-1, 2, 2, 2, 0],
                [-1, 2, 2, 2, 2],
            ]
            .map(at);
            let [h1, h2, h3, h4] = [
                [-1, 4, 0, 0, 0],
                [-1, 4, 2, 0, 0],
                [-1, 4, 2, 2, 0],
                [-1, 4, 2, 2, 2],
            ]
            .map(at);
            let p = s + z + w + q + r;
            let mut v = vec![g4 - p, g4 - p + h1 + 2 * (h2 + h3 + h4) - 8 * z];
            let costs = [
                [0, 2 * s - g0, 0],
                [0, 2 * s - g1, 2 * (s + z) - g1 - h1],
                [0, 2 * s - g2, 2 * (s + z + w) - g2 - h2],
                [0, 2 * s - g3, 2 * (p - r) - g3 - h3],
                [0, 2 * s - g4, 2 * p - g4 - h4],
            ];
            for (ix, times) in [
                ([0, 1, 0], [1, 1, 0]),
                ([0, 4, 0], [1, 1, 0]),
                ([2, 3, 4], [1, 1, 1]),
                ([3, 4, 0], [1, 2, 0]),
                ([1, 2, 3], [1, 2, 1]),
            ] {
                if m < 11 && ix[0] == 1 {
                    continue;
                }
                for b in 0..if times[2] == 0 { 9 } else { 27 } {
                    let mut total = 2 * s;
                    for k in 0..3 {
                        total -= times[k] * costs[ix[k]][(b / [1, 3, 9][k]) % 3]
                    }
                    v.push(total)
                }
            }
            if m >= 11 {
                for c in costs[2] {
                    v.push(s - c)
                }
            }
            rr.push(v);
        }
        let mut out: Vec<P> = (0..7)
            .map(|j| std::array::from_fn(|i| i128::from(i == j)))
            .collect();
        for j in 0..rr[0].len() {
            let v = std::array::from_fn(|i| rr[i][j]);
            if !out.contains(&v) {
                out.push(v)
            }
        }
        out
    }
    fn dot(x: P, y: P) -> i128 {
        x.iter().zip(y).map(|(&a, b)| a * b).sum()
    }
    fn rays(l: &str) -> Vec<P> {
        let v = nums(l.split_once(']').unwrap().1);
        assert_eq!(v.len() % 7, 0);
        assert!(!v.is_empty());
        v.chunks(7)
            .map(|x| std::array::from_fn(|i| x[i] as i128))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }
    type B = [i64; 4];
    fn spin(t: B) -> Set<B> {
        (0..16)
            .map(|i| std::array::from_fn(|j| t[j] + if i >> j & 1 == 1 { 1 } else { -1 }))
            .filter(|w: &B| w[3] >= 0 && w.windows(2).all(|p| p[0] >= p[1]))
            .collect()
    }
    fn cas(w: B) -> i64 {
        let v = (0..4)
            .map(|i| w[i] * (w[i] + 14 - 4 * i as i64))
            .sum::<i64>();
        assert_eq!(v % 4, 0);
        v / 4
    }
    fn dim(w: B) -> i128 {
        let d = |v: B| {
            let mut t = 1i128;
            for i in 0..4 {
                let x = (v[i] + 7 - 2 * i as i64) as i128;
                t *= x;
                for j in 0..i {
                    let y = (v[j] + 7 - 2 * j as i64) as i128;
                    t *= y * y - x * x
                }
            }
            t
        };
        assert_eq!(d(w) % d([0; 4]), 0);
        d(w) / d([0; 4])
    }
    fn expand(z: i64) -> B {
        [z / 1000, z / 100 % 10, z / 10 % 10, z % 10]
    }
    pub fn verify() {
        let a = data();
        let mut bank = M::new();
        let mut tree = vec![];
        let mut extra = vec![];
        let mut transfer = M::<_, Vec<i64>>::new();
        for l in include_str!("ten_seven_trees.log").lines() {
            let z = nums(l);
            if l.starts_with("type ") {
                let minimal = nums(
                    include_str!("ten_seven_tree_verify.log")
                        .lines()
                        .find(|l| l.starts_with(&format!("T{} necessary hits ", z[0])))
                        .unwrap()
                        .split_once("hits ")
                        .unwrap()
                        .1,
                )
                .into_iter()
                .map(|x| x as usize)
                .collect::<Vec<_>>();
                let nodes = nums(
                    l.split_once(" nodes ")
                        .unwrap()
                        .1
                        .split_once(" loops ")
                        .unwrap()
                        .0,
                );
                let mut edges = vec![];
                for (i, &v) in nodes.iter().enumerate() {
                    if v % 10 != 0 {
                        transfer.entry((v, v)).or_default().push(z[0]);
                    }
                    for (j, &w) in nodes.iter().enumerate().skip(i + 1) {
                        if (0..4)
                            .map(|p| (v / 10i64.pow(p) % 10 - w / 10i64.pow(p) % 10).abs())
                            .sum::<i64>()
                            == 2
                        {
                            edges.push((i, j))
                        }
                    }
                }
                let graph_part = l
                    .split_once(" edges ")
                    .unwrap()
                    .1
                    .split_once(" required ")
                    .unwrap()
                    .0;
                assert_eq!(graph_part, format!("{edges:?}"));
                for &(i, j) in &edges {
                    transfer.entry((nodes[i], nodes[j])).or_default().push(z[0]);
                }
                bank.insert(z[0], (minimal, nodes, edges));
            } else if l.starts_with("tree ") {
                let (mini, nodes, edges) = &bank[&z[0]];
                let root = z[1] as usize;
                assert_ne!(nodes[root] % 10, 0);
                let mut set = Set::from([root]);
                let mut q = vec![];
                for (k, &(i, j)) in edges.iter().enumerate() {
                    if z[3] >> k & 1 != 0 {
                        q.push((i, j))
                    }
                }
                let mut pairs = vec![];
                let mut opts = vec![];
                while !q.is_empty() {
                    let i = q
                        .iter()
                        .position(|(i, j)| set.contains(i) ^ set.contains(j))
                        .unwrap();
                    let (v, w) = q.remove(i);
                    let c = if set.contains(&v) { w } else { v };
                    if nodes[c] % 10 != 0 {
                        opts.push((pairs.len(), nodes[c]))
                    }
                    set.insert(v);
                    set.insert(w);
                    pairs.push((nodes[v], nodes[w]));
                }
                let mask = set.iter().map(|&i| 1usize << i).sum::<usize>();
                assert_eq!(mask, z[2] as usize);
                assert!(mini.iter().any(|&m| mask & m == m));
                for flags in 1..1usize << opts.len() {
                    let mut pc = pairs.clone();
                    for (j, &(i, v)) in opts.iter().enumerate() {
                        if flags >> j & 1 == 1 {
                            pc[i] = (v, v)
                        }
                    }
                    extra.push((z[0], nodes[root], pc));
                }
                tree.push((z[0], nodes[root], pairs));
            }
        }
        assert_eq!(tree.len(), 370);
        tree.extend(extra);
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let mut pending: Set<_> = include_str!("ten_seven_child.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(id)
            .collect();
        let (mut n, mut open, mut altered) = (0, 0, 0);
        for l in include_str!("ten_seven_pf.log").lines() {
            if l.starts_with("dual ") {
                continue;
            }
            let key = id(l);
            assert!(pending.remove(&key));
            if l.starts_with("pending ") {
                open += 1;
                continue;
            }
            let b = prices(&a, key);
            let r = rays(rank[&key]);
            let mut total = [0; 7];
            let mut strict = [0; 7];
            let mut tree_count = 0;
            let m = 8 + a.keys[key[0]][0];
            let candidates: Set<W> = a
                .rows
                .iter()
                .filter_map(|(&w, row)| {
                    if w[0] == m && key.iter().any(|&k| row[k] != 0) {
                        Some(w)
                    } else {
                        None
                    }
                })
                .collect();
            let mut labels = Set::new();
            for &t in &candidates {
                for g in spin(t[1..].try_into().unwrap()) {
                    if g[3] > 0 {
                        labels.insert([m - 1, g[0], g[1], g[2], g[3]]);
                    }
                }
            }
            let loops: Vec<_> = labels.into_iter().collect();
            let start = b.len() + tree.len();
            let mut used = false;
            if l.starts_with("surplus ") {
                assert_eq!(key[0], 27);
                for (&w, c) in &a.rows {
                    if w[..3].iter().sum::<i64>() >= 20
                        && w != [8, 6, 6, 0, 0]
                        && w != [8, 6, 6, 2, 0]
                    {
                        assert!(r
                            .iter()
                            .all(|&x| dot(key.map(|j| i128::from(c[j])), x) == 0));
                    }
                }
            }
            for pair in nums(l.split_once(']').unwrap().1).chunks(2) {
                let j = pair[0] as usize;
                let y = i128::from(pair[1]);
                assert!(y > 0);
                if j < 7 {
                    strict[j] += y;
                }
                for i in 0..7 {
                    let v = if j >= start {
                        used = true;
                        tree_count += 1;
                        let value = |w: W| a.rows.get(&w).map_or(0, |r| i128::from(r[key[i]]));
                        if j < start + loops.len() {
                            let w = loops[j - start];
                            value(w)
                                - candidates
                                    .iter()
                                    .filter(|t| (1..5).all(|d| (w[d] - t[d]).abs() == 1))
                                    .map(|&t| value(t))
                                    .sum::<i128>()
                        } else {
                            assert!(l.starts_with("surplus "));
                            let x = value([8, 6, 6, 0, 0]);
                            let y = value([8, 6, 6, 2, 0]);
                            let ds = value([9, 5, 5, 1, 1]) - x - y;
                            let dr = value([9, 5, 5, 3, 1]) - y;
                            [dr, 11 * ds + 9 * dr - x - 5 * y][j - start - loops.len()]
                        }
                    } else if j < b.len() {
                        b[j][i]
                    } else {
                        let (top, root, edges) = &tree[j - b.len()];
                        if j >= b.len() + 370 {
                            tree_count += 1;
                        }
                        let at = |d: i64, t: i64| {
                            let [w, x, y, z] = expand(t);
                            a.rows
                                .get(&[8 + a.keys[key[0]][0] - d, w, x, y, z])
                                .map_or(0, |row| i128::from(row[key[i]]))
                        };
                        let mut v = at(1, *root) - 2 * at(0, *top);
                        for &(k, l) in edges {
                            if k == l {
                                assert!(transfer[&(k, l)].contains(top));
                                v += at(1, k)
                                    - transfer[&(k, l)].iter().map(|&q| at(0, q)).sum::<i128>();
                                continue;
                            }
                            v += at(1, k) + at(1, l);
                            for &u in &transfer[&(k, l)] {
                                v -= 2 * at(0, u)
                            }
                        }
                        v
                    };
                    total[i] += y * v;
                }
            }
            assert!(used && tree_count > 0 && strict.iter().any(|&q| q > 0));
            assert!(r.iter().all(|&x| dot(x, total) <= 0));
            let mut positive = 0;
            for i in 0..7 {
                positive += total[i].abs();
            }
            let bump = 1 + positive * r.iter().flatten().max().unwrap();
            let j = strict.iter().position(|&q| q > 0).unwrap();
            total[j] += bump;
            assert!(r.iter().any(|&x| dot(x, total) > 0));
            altered += 1;
            n += 1;
        }
        assert!(pending.is_empty());
        assert_eq!((n, open), (108, 549));
        println!("{} trees, {n} strict certificates, {altered} coordinate mutations rejected, {open} undecided",tree.len());
    }
}
fn main() {
    cert::verify()
}
