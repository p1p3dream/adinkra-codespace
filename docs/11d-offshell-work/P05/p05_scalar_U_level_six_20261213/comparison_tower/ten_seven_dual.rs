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
            let i = (0..bas.len())
                .filter(|&i| matrix[i][0] < 0)
                .min_by_key(|&i| bas[i])
                .expect("no contradiction");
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
    pub fn run() {
        let a = data();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let mut pending: Set<_> = include_str!("ten_seven_extension.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(id)
            .collect();
        let (mut max, mut closed, mut open, mut mix) = (0, 0, 0, 0);
        for l in include_str!("ten_seven_fan.log").lines().take(6620) {
            let key = id(l);
            assert!(pending.remove(&key));
            let p = prices(&a, key);
            if l.starts_with("cut ") {
                let (w, k) = prove(&p, &rays(rank[&key]));
                max = max.max(k);
                closed += 1;
                mix += usize::from(w.len() > 2);
                println!("{key:?} {w:?}");
            } else {
                let v = rays(if l.starts_with("same ") {
                    rank[&key]
                } else {
                    assert!(l.starts_with("narrow "));
                    l
                });
                assert!((0..7).all(|j| v.iter().any(|x| x[j] > 0)));
                assert!(v.iter().all(|&x| p.iter().all(|&y| dot(x, y) >= 0)));
                open += 1;
            }
        }
        assert!(pending.is_empty());
        assert_eq!((closed, open), (3155, 3465));
        println!("strict dual certificates {closed} incl {mix} with more than two terms; max pivots {max}; open rows checked {open}")
    }
}
fn main() {
    cert::run()
}
