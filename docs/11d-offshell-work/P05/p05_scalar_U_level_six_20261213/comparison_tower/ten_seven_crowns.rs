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
    fn gcd(mut a: i128, mut b: i128) -> i128 {
        while b != 0 {
            (a, b) = (b, a % b)
        }
        a.abs()
    }
    fn prove(p: &[P], r: &[P]) -> (Vec<(usize, i128)>, usize) {
        // Each row: 0 = constant + ray variables + slack variables. Basic coefficient negative.
        let mut matrix = Vec::new();
        let mut bas = vec![];
        let n = 1 + r.len();
        for (i, &x) in p.iter().enumerate() {
            if i >= 7 && r.iter().all(|&v| dot(x, v) >= 0) {
                continue;
            }
            let mut row = vec![0i128; n + p.len()];
            row[0] = -i128::from(i < 7);
            row[n + i] = -1;
            for (j, &v) in r.iter().enumerate() {
                row[1 + j] = dot(x, v);
            }
            matrix.push(row);
            bas.push(n + i);
        }
        for step in 0..1000 {
            let Some(i) = (0..bas.len())
                .filter(|&i| matrix[i][0] < 0)
                .min_by_key(|&i| bas[i])
            else {
                return (vec![], step);
            };
            let line = matrix[i].clone();
            if let Some(j) = (1..line.len()).find(|&j| line[j] > 0) {
                for (k, row) in matrix.iter_mut().enumerate() {
                    if k == i {
                        for x in row {
                            *x = -*x
                        }
                        continue;
                    }
                    let v = row[j];
                    if v == 0 {
                        continue;
                    }
                    for (x, &b) in row.iter_mut().zip(&line) {
                        *x = *x * line[j] - b * v
                    }
                    let d = row.iter().copied().fold(0, gcd);
                    for x in row {
                        *x /= d
                    }
                }
                bas[i] = j;
            } else {
                let weights: Vec<_> = (0..p.len())
                    .filter(|&j| line[n + j] < 0)
                    .map(|j| (j, -line[n + j]))
                    .collect();
                assert!(weights.iter().any(|&(k, y)| k < 7 && y > 0));
                let price: P =
                    std::array::from_fn(|i| weights.iter().map(|&(j, z)| p[j][i] * z).sum());
                assert!(r.iter().all(|&x| dot(x, price) <= 0));
                assert!(r
                    .iter()
                    .any(|&x| weights.iter().any(|&(i, _)| i < 7 && x[i] > 0)));
                return (weights, step);
            }
        }
        panic!("pivot limit")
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
    #[derive(Default)]
    struct Graph {
        nodes: Vec<i64>,
        loops: Vec<usize>,
        edges: Vec<(usize, usize)>,
        tree: Vec<(usize, i64)>,
    }
    fn graphs() -> M<i64, Graph> {
        let mut all = M::new();
        for l in include_str!("ten_seven_trees.log").lines() {
            if let Some(body) = l.strip_prefix("type ") {
                let (a, b) = body.split_once(" nodes ").unwrap();
                let (b, c) = b.split_once(" loops ").unwrap();
                let (c, d) = c.split_once(" edges ").unwrap();
                let edges = nums(d.split_once(" required ").unwrap().0)
                    .chunks(2)
                    .map(|x| (x[0] as usize, x[1] as usize))
                    .collect();
                assert!(all
                    .insert(
                        a.parse::<i64>().unwrap(),
                        Graph {
                            nodes: nums(b),
                            loops: nums(c).into_iter().map(|x| x as usize).collect(),
                            edges,
                            tree: vec![]
                        }
                    )
                    .is_none());
            } else if l.starts_with("tree ") {
                let x = nums(l);
                let t = all.get_mut(&x[0]).unwrap();
                let i = x[1] as usize;
                assert!(t.loops.contains(&i));
                let mut m = 1i64 << i;
                for _ in 0..t.nodes.len() {
                    for (k, &(v, w)) in t.edges.iter().enumerate() {
                        let pair = (1 << v) | (1 << w);
                        if x[3] >> k & 1 != 0 && m & pair != 0 {
                            m |= pair
                        }
                    }
                }
                assert_eq!(m, x[2]);
                assert_eq!(m.count_ones(), x[3].count_ones() + 1);
                t.tree.push((i, x[3]))
            }
        }
        assert_eq!(all.len(), 11);
        all
    }
    fn add(x: P, y: P, c: i128) -> P {
        std::array::from_fn(|i| x[i] + c * y[i])
    }
    fn rows(a: &Table, key: [usize; 7], g: &M<i64, Graph>) -> Vec<P> {
        let m = 8 + a.keys[key[0]][0];
        let at = |h: i64, b: i64| {
            a.rows
                .get(&[h, b / 1000, b / 100 % 10, b / 10 % 10, b % 10])
                .map_or([0; 7], |x| key.map(|k| x[k] as i128))
        };
        let top = |t| at(m, t);
        let u = |t| at(m - 1, t);
        let mut bank = prices(a, key);
        let mut edge = M::new();
        for (&t, graph) in g {
            let nodes = &graph.nodes;
            for &(i, j) in &graph.edges {
                let (v, w) = (nodes[i], nodes[j]);
                let f = edge.entry((v, w)).or_insert_with(|| add(u(v), u(w), 1));
                *f = add(*f, top(t), -2);
            }
        }
        for (&t, graph) in g {
            for &(root, bits) in &graph.tree {
                let mut p = add(u(graph.nodes[root]), top(t), -2);
                for (k, &(i, j)) in graph.edges.iter().enumerate() {
                    if bits >> k & 1 == 1 {
                        p = add(p, edge[&(graph.nodes[i], graph.nodes[j])], 1)
                    }
                }
                bank.push(p);
            }
        }
        bank
    }
    pub fn main0() {
        let a = data();
        let g = graphs();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let mut groups = M::new();
        let mut outcomes = M::new();
        let mut checked = Set::new();
        for l in include_str!("ten_seven_apply.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
        {
            let key = id(l);
            assert!(checked.insert(key));
            let r = rays(rank[&key]);
            let height = |w: W, j: usize| w[..j].iter().sum::<i64>();
            let high = |j| 12 + key.iter().map(|&i| height(a.keys[i], j)).max().unwrap();
            let zero = |p: P| r.iter().all(|&x| dot(x, p) == 0);
            let price = |w: W| a.rows.get(&w).map_or([0; 7], |c| key.map(|i| c[i] as i128));
            let mut faces = M::new();
            for j in [3, 4] {
                let h = high(j);
                let mut set = vec![];
                for (&w, c) in &a.rows {
                    if height(w, j) < h {
                        continue;
                    }
                    let p = key.map(|i| c[i] as i128);
                    if p == [0; 7] || zero(p) {
                        continue;
                    }
                    assert_eq!(height(w, j), h);
                    set.push(w);
                }
                assert!(!set.is_empty());
                faces.insert(j, set);
            }
            let f = &faces[&4];
            let z = &faces[&3];
            let mut tape = M::<_, M<i64, P>>::new();
            let mut bank = rows(&a, key, &g);
            let old = bank.len();
            for &w in f {
                let [a, b, c, d, l] = w;
                let x = (a + b - c - d) / 2;
                let y = (a + c - b - d) / 2;
                let h = (a + d - b - c).abs() / 2;
                for i in (y..=x).step_by(2) {
                    for k in (h..=y).step_by(2) {
                        let b = tape.entry((i, k)).or_default().entry(l).or_insert([0; 7]);
                        *b = add(*b, price(w), 1);
                    }
                }
            }
            for (_, mut row) in tape {
                let high = *row.keys().next_back().unwrap();
                for j in (1..=high).rev() {
                    let y = row.get(&j).copied().unwrap_or([0; 7]);
                    bank.push(y);
                    for (l, k) in [(j - 1, 2), (j - 2, 1)] {
                        if l >= 0 {
                            let p = row.entry(l).or_insert([0; 7]);
                            *p = add(*p, y, -k);
                        }
                    }
                }
                let p = row.get(&0).copied().unwrap_or([0; 7]);
                bank.push(p);
                bank.push(p.map(|v| -v));
            }
            if high(4) > 12 {
                for &w in f {
                    if w[0] < 12 {
                        continue;
                    }
                    let mut m = price(w).map(|x| -x);
                    for &q in f {
                        if (0..5).all(|k| (w[k] - q[k]).abs() == 1) {
                            m = add(m, price(q), 1)
                        }
                    }
                    bank.push(m);
                }
            }
            let start = bank.len();
            let mut corner = false;
            if high(4) == 24 && high(3) == 22 {
                let t = price([10, 6, 6, 2, 0]);
                let y = price([8, 8, 4, 4, 2]);
                let d = add(t, y, -1);
                let mut expected = M::new();
                for w in [
                    [6, 6, 6, 6, 0],
                    [7, 7, 5, 5, 1],
                    [8, 6, 6, 4, 2],
                    [8, 8, 4, 4, 0],
                    [9, 5, 5, 5, 3],
                    [9, 7, 5, 3, 1],
                    [10, 6, 4, 4, 2],
                    [10, 6, 6, 2, 0],
                    [11, 5, 5, 3, 1],
                    [12, 4, 4, 4, 0],
                ] {
                    expected.insert(w, t);
                }
                for &w in &[[6, 6, 6, 6, 0], [8, 8, 4, 4, 0]] {
                    expected.insert(w, d);
                }
                for &w in &[
                    [6, 6, 6, 6, 2],
                    [8, 8, 4, 4, 2],
                    [7, 7, 5, 5, 3],
                    [8, 6, 6, 4, 0],
                    [8, 8, 6, 2, 0],
                ] {
                    expected.insert(w, y);
                }
                expected.insert([9, 7, 5, 3, 1], add(t, y, 1));
                let three = z
                    .iter()
                    .all(|&w| matches!(w, [10, 6, 6, 2, 0] | [8, 8, 6, 2, 0] | [8, 8, 6, 0, 0]))
                    && [[11, 5, 5, 3, 1], [11, 5, 5, 1, 1]]
                        .iter()
                        .all(|&w| zero(add(price(w), t, -1)));
                if three
                    && f.iter().all(|w| expected.contains_key(w))
                    && expected.iter().all(|(&w, &p)| zero(add(price(w), p, -1)))
                {
                    corner = true;
                    bank.push(d.map(|x| -x));
                }
            }
            let mut distinct = Set::new();
            let used: Vec<_> = bank
                .iter()
                .enumerate()
                .filter_map(|(i, &p)| {
                    if i < 7 || distinct.insert(p) && r.iter().any(|&x| dot(x, p) < 0) {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            let (w, _) = prove(&used.iter().map(|&i| bank[i]).collect::<Vec<_>>(), &r);
            if w.is_empty() {
                *groups
                    .entry((key[0], z.clone(), f.len(), corner))
                    .or_insert(0) += 1;
                println!("pending {key:?} corner {corner}");
                *outcomes.entry("pending").or_insert(0) += 1;
            } else {
                let u: Vec<_> = w.iter().map(|&(i, v)| (used[i], v)).collect();
                assert!(u.iter().any(|&(i, _)| i >= old));
                let tag = if u.iter().any(|&(i, _)| i >= start) {
                    "corner"
                } else {
                    "doublet"
                };
                *outcomes.entry(tag).or_insert(0) += 1;
                println!("{tag} {key:?} {u:?}");
            }
        }
        assert_eq!(checked.len(), 1261);
        for ((i, z, n, c), k) in groups {
            println!("family {i} n {k} four {n} corner {c} three {z:?}")
        }
        println!("totals {outcomes:?}");
    }
}
fn main() {
    cert::main0()
}
