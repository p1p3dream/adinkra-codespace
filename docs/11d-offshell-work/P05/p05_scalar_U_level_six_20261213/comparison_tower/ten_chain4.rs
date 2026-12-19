mod four {
    include!("ten_sparse.rs");
    type P = [i128; 4];
    fn dot(x: P, y: P) -> i128 {
        (0..4).map(|j| x[j] * y[j]).sum()
    }
    fn sum(x: P, y: P, t: i128) -> P {
        std::array::from_fn(|j| x[j] + t * y[j])
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn prim(x: P) -> P {
        let g = x.iter().copied().fold(0, gcd).max(1);
        x.map(|i| i / g)
    }
    fn unit(j: usize) -> P {
        std::array::from_fn(|k| i128::from(j == k))
    }
    struct Poly {
        v: Vec<P>,
        h: Vec<P>,
    }
    impl Poly {
        fn new() -> Self {
            let v: Vec<_> = (0..4).map(unit).collect();
            Self { v: v.clone(), h: v }
        }
        fn cut(&mut self, c: P) {
            let c = prim(c);
            if !self.v.iter().any(|&x| dot(x, c) < 0) {
                return;
            }
            let mut b = Set::new();
            for &x in &self.v {
                let f = dot(x, c);
                if f < 0 {
                    continue;
                }
                b.insert(x);
                if f == 0 {
                    continue;
                }
                for &y in &self.v {
                    let g = dot(y, c);
                    if g >= 0 {
                        continue;
                    }
                    // Two independent common active normals give an edge in the four-dimensional cone.
                    let mut a = None;
                    let mut edge = false;
                    for &r in &self.h {
                        if dot(r, x) == 0 && dot(r, y) == 0 {
                            if let Some(z) = a {
                                if r != z && r.map(|i| -i) != z {
                                    edge = true;
                                    break;
                                }
                            } else {
                                a = Some(r);
                            }
                        }
                    }
                    if edge {
                        let z = prim(std::array::from_fn(|j| f * y[j] - g * x[j]));
                        assert_eq!(dot(z, c), 0);
                        b.insert(z);
                    }
                }
            }
            self.v = b.into_iter().collect();
            self.h.push(c);
        }
        fn zero(&self, c: P) -> bool {
            self.v.iter().all(|&v| dot(c, v) == 0)
        }
        fn eq(&mut self, c: P) {
            self.cut(c);
            self.cut(c.map(|i| -i));
        }
        fn dead(&self) -> bool {
            (0..4).any(|i| self.zero(unit(i)))
        }
    }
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
    pub fn run() {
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
        fn near(x: W, y: W) -> bool {
            (0..5).map(|i| (x[i] - y[i]).abs()).sum::<i64>() == 2
        }
        for l in include_str!("ten_four_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let v = nums(l);
            let ids: [usize; 4] = std::array::from_fn(|j| v[j] as usize);
            let mut rays: Vec<P> = v[4..]
                .chunks(4)
                .map(|r| std::array::from_fn(|i| i128::from(r[i])))
                .collect();
            let mc = |w: W| ids.map(|i| i128::from(a.rows[&w][i]));
            let mut maps = M::new();
            let mut bad = false;
            for k in 0..32 {
                let mut next = rays.clone();
                let zero = |r: P| rays.iter().all(|v| dot(r, *v) == 0);
                let mut add = |rule: P, u: W, w: W, kind: usize| {
                    if next.iter().any(|&v| dot(v, rule) < 0) {
                        println!("{ids:?} kind {kind} at {u:?} parent {w:?} require {rule:?}");
                    }
                    let mut z = Set::new();
                    for &x in &next {
                        let dx = dot(x, rule);
                        if dx >= 0 {
                            z.insert(x);
                        }
                        if dx > 0 {
                            for &y in &next {
                                let dy = dot(y, rule);
                                if dy < 0 {
                                    z.insert(prim(std::array::from_fn(|j| dx * y[j] - dy * x[j])));
                                }
                            }
                        }
                    }
                    next = z.into_iter().collect();
                };
                let types: Vec<_> = spec
                    .iter()
                    .filter_map(|(&u, sp)| {
                        let es = ids
                            .iter()
                            .flat_map(|&i| sp[i].iter().map(|a| i128::from(a.0)))
                            .collect::<Set<_>>();
                        if es.is_empty() || es.len() > 2 {
                            return None;
                        }
                        let par = parents[&u]
                            .iter()
                            .copied()
                            .filter(|&w| !zero(mc(w)))
                            .collect::<Vec<_>>();
                        Some((u, es, par))
                    })
                    .collect();
                for (u, es, par) in &types {
                    if es.len() == 1 && pf(*u) != 0 {
                        for &w in par {
                            maps.insert(w, (*es.first().unwrap(), pf(*u)));
                        }
                    }
                }
                let mut new = vec![];
                for &(u, ref es, ref par) in &types {
                    if es.len() != 2 {
                        continue;
                    }
                    let lo = *es.first().unwrap();
                    let hi = *es.last().unwrap();
                    for &w in par {
                        let Some(&(n, d)) = maps.get(&w) else {
                            continue;
                        };
                        let slope = n * pf(u);
                        if slope == lo * d || slope == hi * d {
                            continue;
                        }
                        let adj = par
                            .iter()
                            .copied()
                            .filter(|&q| near(q, w))
                            .filter(|q| {
                                maps.get(q).map_or(true, |&(a, b)| {
                                    a * pf(u) * d + b * slope == (lo + hi) * b * d
                                })
                            })
                            .collect::<Vec<_>>();
                        let gain = adj.iter().fold(mc(w).map(|x| -x), |r, &q| sum(r, mc(q), 1));
                        add(gain, u, w, 1);
                        if adj.len() == 1 && zero(gain) && pf(u) != 0 {
                            let v = adj[0];
                            let (a, b) = ((lo + hi) * d - slope, d * pf(u));
                            let g = gcd(a, b);
                            new.push((v, (a / g, b / g), u));
                        }
                    }
                }
                let mut growth = false;
                for (w, (num, den), u) in new {
                    let row = ids.map(|i| a.pf.get(&w).map_or(0, |v| i128::from(v[i])));
                    let z = std::array::from_fn(|j| row[j] * den - scale(w) * num * mc(w)[j]);
                    add(z, u, w, 2);
                    add(z.map(|n| -n), u, w, 2);
                    if !maps.contains_key(&w) {
                        maps.insert(w, (num, den));
                        growth = true;
                    }
                }
                bad = (0..4).any(|i| next.iter().all(|z| z[i] == 0));
                if bad || !growth && next == rays {
                    break;
                }
                rays = next;
                assert!(k < 31);
            }
            println!(
                "list {ids:?} bad {bad} anchored {} rays {rays:?}",
                maps.len()
            );
        }
    }
}
fn main() {
    four::run();
}
