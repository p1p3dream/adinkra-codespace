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
    const DEN: i128 = 3628800;
    fn graph(t: B, g: &[B]) -> Vec<Vec<i128>> {
        let n = g.len();
        let mut b = vec![vec![0; n]; n];
        for i in 0..n {
            let mut sides = vec![];
            for j in i..n {
                if (i == j && g[i][3] > 0)
                    || (0..4).map(|k| (g[i][k] - g[j][k]).abs()).sum::<i64>() == 2
                {
                    sides.push(j)
                }
            }
            let c = |k| cas(g[k]) as i128;
            let a = 9 * dim(g[i]) * DEN - b[i].iter().sum::<i128>();
            let u = (5 * c(i) + 4 * (9 + cas(t) as i128)) * dim(g[i]) * DEN
                - (0..i).map(|j| c(j) * b[i][j]).sum::<i128>();
            if let &[j, k] = sides.as_slice() {
                let p = (u - c(k) * a) / (c(j) - c(k));
                b[i][j] = p;
                b[i][k] = a - p;
            } else if let &[j] = sides.as_slice() {
                b[i][j] = a
            } else {
                panic!("{t:?} {i} {sides:?}")
            }
            for j in sides {
                assert!(b[i][j] > 0);
                b[j][i] = b[i][j]
            }
            assert_eq!(b[i].iter().sum::<i128>(), 9 * dim(g[i]) * DEN);
            assert_eq!(
                (0..n).map(|j| b[i][j] * c(j)).sum::<i128>(),
                (5 * c(i) + 4 * (9 + cas(t) as i128)) * dim(g[i]) * DEN
            )
        }
        b
    }
    const PRIME: i128 = 1009;
    fn inv(x: i128) -> i128 {
        (1..PRIME)
            .find(|&y| (x * y).rem_euclid(PRIME) == 1)
            .unwrap()
    }
    type Mat = Vec<Vec<i128>>;
    fn times(a: &Mat, b: &Mat) -> Mat {
        a.iter()
            .map(|v| {
                (0..v.len())
                    .map(|j| v.iter().enumerate().map(|(i, x)| x * b[i][j]).sum::<i128>() % PRIME)
                    .collect()
            })
            .collect()
    }
    // Columns of the expanded cubic at another prime.
    fn full(a: &Mat, mask: usize) -> bool {
        let n = a.len();
        let mut v: Mat = a
            .iter()
            .map(|r| {
                (0..n)
                    .filter(|j| (mask >> j) & 1 == 0)
                    .map(|j| r[j])
                    .collect()
            })
            .collect();
        for j in 0..v[0].len() {
            let Some(k) = (j..n).find(|&k| v[k][j] != 0) else {
                return false;
            };
            v.swap(k, j);
            let d = inv(v[j][j]);
            for k in j + 1..n {
                let f = v[k][j] * d % PRIME;
                for l in j..v[k].len() {
                    v[k][l] = (v[k][l] - f * v[j][l]).rem_euclid(PRIME)
                }
            }
        }
        true
    }
    fn name(w: B) -> i64 {
        w.into_iter().fold(0, |x, i| 10 * x + i)
    }
    fn expand(z: i64) -> B {
        [z / 1000, z / 100 % 10, z / 10 % 10, z % 10]
    }
    fn proof(top: i64) -> (Set<usize>, Vec<i64>, Vec<(usize, usize)>) {
        let t = expand(top);
        let g: Vec<_> = spin(t).into_iter().collect();
        let mut op = graph(t, &g);
        let mut edges = vec![];
        for i in 0..g.len() {
            let k = inv(DEN * dim(g[i]));
            for j in 0..g.len() {
                if i < j && op[i][j] > 0 {
                    edges.push((i, j))
                }
                op[i][j] = op[i][j] * k % PRIME
            }
        }
        let b = times(&op, &op);
        let c = times(&op, &b);
        for i in 0..g.len() {
            for j in 0..g.len() {
                op[i][j] = (c[i][j] - 11 * b[i][j] + 3 * op[i][j] + 135 * i128::from(i == j))
                    .rem_euclid(PRIME)
            }
        }
        let mut mini = Set::new();
        let high = |w: B| 2 * (w[0] + w[1]) + w[2] + w[3];
        for mask in 1..(1usize << g.len()) {
            if mini.iter().any(|&m| mask & m == m) {
                continue;
            }
            if full(&op, mask)
                || top == 3311 && (0..g.len()).all(|j| mask >> j & 1 != 0 || high(g[j]) < high(t))
            {
                mini.insert(mask);
            }
        }
        println!("T{top} necessary hits {mini:?}");
        (mini, g.iter().copied().map(name).collect(), edges)
    }
    pub fn verify() {
        let a = data();
        let mut bank = M::new();
        let mut tree = vec![];
        let mut transfer = M::<_, Vec<i64>>::new();
        for l in include_str!("ten_seven_trees.log").lines() {
            let z = nums(l);
            if l.starts_with("type ") {
                let (minimal, nodes, edges) = proof(z[0]);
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
                while !q.is_empty() {
                    let i = q
                        .iter()
                        .position(|(i, j)| set.contains(i) ^ set.contains(j))
                        .unwrap();
                    let (v, w) = q.swap_remove(i);
                    set.insert(v);
                    set.insert(w);
                    pairs.push((nodes[v], nodes[w]));
                }
                let mask = set.iter().map(|&i| 1usize << i).sum::<usize>();
                assert_eq!(mask, z[2] as usize);
                assert!(mini.iter().any(|&m| mask & m == m));
                tree.push((z[0], nodes[root], pairs));
            }
        }
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let mut pending: Set<_> = include_str!("ten_seven_fan.log")
            .lines()
            .filter(|l| l.starts_with("narrow ") || l.starts_with("same "))
            .map(id)
            .collect();
        let (mut n, mut open, mut altered) = (0, 0, 0);
        for l in include_str!("ten_seven_apply.log").lines() {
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
            for pair in nums(l.split_once(']').unwrap().1).chunks(2) {
                let j = pair[0] as usize;
                let y = i128::from(pair[1]);
                assert!(y > 0);
                if j < 7 {
                    strict[j] += y;
                }
                for i in 0..7 {
                    let v = if j < b.len() {
                        b[j][i]
                    } else {
                        let (top, root, edges) = &tree[j - b.len()];
                        tree_count += 1;
                        let at = |d: i64, t: i64| {
                            let [w, x, y, z] = expand(t);
                            a.rows
                                .get(&[8 + a.keys[key[0]][0] - d, w, x, y, z])
                                .map_or(0, |row| i128::from(row[key[i]]))
                        };
                        let mut v = at(1, *root) - 2 * at(0, *top);
                        for &(k, l) in edges {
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
            assert!(tree_count > 0 && strict.iter().any(|&q| q > 0));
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
        assert_eq!((n, open), (2204, 1261));
        println!("{} trees, {n} strict certificates, {altered} coordinate mutations rejected, {open} undecided",tree.len());
    }
}
fn main() {
    cert::verify()
}
