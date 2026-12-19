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
    fn rows(
        a: &Table,
        key: [usize; 7],
        g: &M<i64, Graph>,
        r: &[P],
    ) -> (Vec<P>, usize, M<W, P>, i32) {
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
        let start = bank.len();
        let mut loop_cost = M::new();
        for (&t, graph) in g {
            for &node in &graph.loops {
                let v = graph.nodes[node];
                let b = loop_cost.entry(v).or_insert_with(|| u(v));
                *b = add(*b, top(t), -1);
            }
        }
        for (&t, graph) in g {
            for &(root, bits) in &graph.tree {
                let mut mark = 1usize << root;
                let mut left = bits;
                let mut terms = vec![add(u(graph.nodes[root]), top(t), -2)];
                while left > 0 {
                    let (k, &(i, j)) = graph
                        .edges
                        .iter()
                        .enumerate()
                        .find(|(k, &(i, j))| left >> k & 1 == 1 && (mark >> i ^ mark >> j) & 1 != 0)
                        .unwrap();
                    let child = if mark >> i & 1 == 0 { i } else { j };
                    let n = terms.len();
                    for q in 0..n {
                        let x = terms[q];
                        terms[q] = add(x, edge[&(graph.nodes[i], graph.nodes[j])], 1);
                        if graph.loops.contains(&child) {
                            terms.push(add(x, loop_cost[&graph.nodes[child]], 1));
                        }
                    }
                    left ^= 1 << k;
                    mark |= 1 << child;
                }
                bank.extend(terms.into_iter().skip(1));
            }
        }
        let base = bank.len();
        let mut expense = M::<W, P>::new();
        for (&w, c) in a.rows.iter().filter(|(w, _)| w[0] == m) {
            let t = key.map(|i| c[i] as i128);
            if t == [0; 7] {
                continue;
            }
            for signs in 0..16 {
                let b: W = std::array::from_fn(|k| {
                    if k == 0 {
                        m - 1
                    } else {
                        w[k] + if (signs >> (k - 1)) & 1 == 0 { 1 } else { -1 }
                    }
                });
                if b[4] <= 0 || !b[1..].windows(2).all(|x| x[0] >= x[1]) {
                    continue;
                }
                let u = expense.entry(b).or_insert_with(|| {
                    a.rows
                        .get(&b)
                        .map_or([0; 7], |c| key.map(|i| i128::from(c[i])))
                });
                *u = add(*u, t, -1);
            }
        }
        bank.extend(expense.values().copied());
        let h3 = 12
            + key
                .iter()
                .map(|&j| a.keys[j][..3].iter().sum::<i64>())
                .max()
                .unwrap();
        let val = |w: W| a.rows.get(&w).map_or([0; 7], |c| key.map(|j| c[j] as i128));
        let zero = |w: W| r.iter().all(|&v| dot(v, val(w)) == 0);
        let mut sym = 0;
        if (h3 - 2) % 3 == 0 {
            let k = (h3 - 2) / 3;
            let cell = |[d, e]: [i64; 2]| [k + 2, k, k, d, e];
            let scalar = cell([0, 0]);
            let vect = cell([2, 0]);
            if a.rows
                .keys()
                .all(|&w| w[..3].iter().sum::<i64>() < h3 || w == scalar || w == vect || zero(w))
            {
                let x = val(scalar);
                let y = val(vect);
                let ds = add(add(val([k + 3, k - 1, k - 1, 1, 1]), x, -1), y, -1);
                let dr = add(val([k + 3, k - 1, k - 1, 3, 1]), y, -1);
                bank.push(dr);
                let gap = add(x, y, 5);
                bank.push(add(add(gap.map(|v| -v), ds, 11), dr, 9));
                sym = 1;
                if zero(scalar) {
                    bank.push(add(add(y.map(|v| -5 * v), ds, 7), dr, 5));
                    sym = 2;
                }
                if zero(vect) {
                    bank.push(add(x.map(|v| -v), ds, 4));
                    sym = 3;
                }
            }
        }
        (bank, base, expense, sym)
    }
    type B = [i64; 4];
    fn adj(a: B, b: B) -> bool {
        if a == b {
            return a[3] > 0;
        }
        a.iter().zip(b).map(|(&x, y)| (x - y).abs()).sum::<i64>() == 2
    }
    fn spin(t: B) -> Vec<B> {
        (0..16)
            .map(|m| std::array::from_fn(|i| t[i] + if m >> i & 1 == 0 { 1 } else { -1 }))
            .filter(|b: &B| b[3] >= 0 && b.windows(2).all(|p| p[0] >= p[1]))
            .collect()
    }
    fn layer(a: &Table, key: [usize; 7], h: i64) -> M<B, P> {
        a.rows
            .iter()
            .filter(|(w, v)| w[0] == h && key.iter().any(|&k| v[k] != 0))
            .map(|(w, v)| (w[1..].try_into().unwrap(), key.map(|i| i128::from(v[i]))))
            .collect()
    }
    fn edge(feed: &M<B, P>, cap: &M<B, P>) -> M<(B, B), P> {
        let mut out = M::new();
        let z = [0; 7];
        for (&t, &s) in feed {
            let labels = spin(t);
            for &i in &labels {
                for &j in &labels {
                    if i <= j && adj(i, j) {
                        let row = out.entry((i, j)).or_insert_with(|| {
                            add(*cap.get(&i).unwrap_or(&z), *cap.get(&j).unwrap_or(&z), 1)
                        });
                        *row = add(*row, s, -2);
                    }
                }
            }
        }
        out
    }
    fn entry(a: &Table, key: [usize; 7], r: &[P]) -> Vec<(String, P)> {
        let m = a.keys[key[0]][0] + 8;
        let val = |w: W| {
            a.rows
                .get(&w)
                .map_or([0; 7], |c| key.map(|k| i128::from(c[k])))
        };
        let eq = |s: P, z: P| r.iter().all(|&x| dot(x, s) == dot(x, z));
        let nz = |p: P| !eq(p, [0; 7]);
        let t = val([10, 6, 6, 2, 0]);
        let scalar = val([10, 6, 6, 0, 0]);
        let mut res = vec![];
        let ref4: Set<_> = include_str!("ten_four_face.log")
            .lines()
            .map(|l| label(&nums(l)[2..]))
            .collect();
        if nz(t)
            && eq(val([11, 5, 5, 3, 1]), t)
            && a.rows.keys().all(|&w| {
                let v = val(w);
                (w[..4].iter().sum::<i64>() < 24
                    || eq(v, if ref4.contains(&w) { t } else { [0; 7] }))
                    && (w[..3].iter().sum::<i64>() < 22
                        || [[8, 8, 6, 0, 0], [10, 6, 6, 0, 0], [10, 6, 6, 2, 0]].contains(&w)
                        || !nz(v))
            })
        {
            res.push((
                "cube".into(),
                add(add(val([11, 5, 5, 1, 1]), t, -2), scalar, -1),
            ));
        }
        let mut top = layer(a, key, m);
        top.retain(|_, x| nz(*x));
        let mut first = layer(a, key, m - 1);
        for ((i, j), row) in edge(&top, &first) {
            if i != j {
                res.push((format!("step {i:?} {j:?}"), row));
            }
        }
        if top.len() == 1 && top.contains_key(&[0; 4]) {
            let d = top[&[0; 4]];
            let s = first.entry([1; 4]).or_default();
            *s = add(*s, d, -2);
            res.push(("inject".into(), *s));
            let mut second = layer(a, key, m - 2);
            for j in 0..=4 {
                let blade = std::array::from_fn(|i| if i < j { 2 } else { 0 });
                let x = second.entry(blade).or_default();
                *x = add(
                    *x,
                    d,
                    match j {
                        1 => 0,
                        2 | 3 => -3,
                        _ => -1,
                    },
                ); // add vector descendant G1
                res.push((format!("pure {j}"), *x));
            }
            for ((i, j), row) in edge(&first, &second) {
                res.push((format!("spare {i:?} {j:?}"), row));
            }
        }
        res
    }

    fn hits(a: &Table, key: [usize; 7], r: &[P]) -> Vec<(String, P)> {
        let m = a.keys[key[0]][0] + 8;
        let mut top = layer(a, key, m);
        top.retain(|_, t| r.iter().any(|&x| dot(x, *t) > 0));
        let first = layer(a, key, m - 1);
        let price = edge(&top, &first);
        let mut result = vec![];
        for (&t, &mass) in &top {
            let list = spin(t);
            let start = t.map(|v| v + 1);
            for nu in 0..8 {
                let allowed: Set<B> = list
                    .iter()
                    .copied()
                    .filter(|j| {
                        [nu, 15 - nu].iter().any(|&b| {
                            let mut x = 0;
                            (0..4).all(|h| {
                                x += j[h] - t[h] - if b >> h & 1 > 0 { 1 } else { -1 };
                                x >= 0
                            })
                        })
                    })
                    .collect();
                let mut exact = add(first.get(&start).copied().unwrap_or_default(), mass, -2);
                for &j in &allowed {
                    if j == start {
                        continue;
                    }
                    let i = (0..4).find(|&i| j[i] < t[i]).unwrap();
                    let mut p = j;
                    p[i] += 2;
                    assert!(allowed.contains(&p));
                    if j[3] > 0 {
                        let x = price[&(j, j)];
                        assert!(x.iter().all(|v| v % 2 == 0));
                        exact = add(exact, x.map(|q| q / 2), 1);
                    } else {
                        exact = add(exact, price[&(j, p)], 1);
                    }
                }
                result.push((format!("hit {t:?} {nu}"), exact));
            }
        }
        result
    }
    pub fn run() {
        let a = data();
        let g = graphs();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let mut seen = Set::new();
        let mut pass = 0;
        let mut cut = 0;
        let mut max = 0;
        for l in include_str!("ten_seven_form_tail.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
        {
            let key = id(l);
            assert!(seen.insert(key));
            let r = rays(rank[&key]);
            let mut bank = prices(&a, key)[..7].to_vec();
            let tags = hits(&a, key, &r);
            let start = bank.len();
            bank.extend(tags.iter().map(|x| x.1));
            let mut distinct = Set::new();
            let selected: Vec<_> = bank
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
            let list: Vec<_> = selected.iter().map(|&i| bank[i]).collect();
            let (w, k) = prove(&list, &r);
            max = max.max(k);
            if !w.is_empty() {
                let v: Vec<_> = w.into_iter().map(|(i, x)| (selected[i], x)).collect();
                assert!(v.iter().any(|&(i, _)| i >= start));
                let mut parts = vec![];
                for &(j, y) in &v {
                    if j >= start {
                        parts.push((&tags[j - start].0, y));
                    }
                }
                println!(
                    "cert {key:?} {:?} {parts:?}",
                    v.iter().filter(|(i, _)| *i < start).collect::<Vec<_>>()
                );
                cut += 1;
            } else {
                pass += 1;
                println!("pending {key:?}");
            }
        }
        assert_eq!(seen.len(), 220);
        println!("dual verified {cut} pending {pass} max pivots {max}");
    }
}
fn main() {
    cert::run()
}
