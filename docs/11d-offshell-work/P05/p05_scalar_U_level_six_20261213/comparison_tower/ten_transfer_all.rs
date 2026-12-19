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
        let mut lists = 0;
        let mut count = 0;
        let mut cuts = 0;
        for l in include_str!("ten_four_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let v = nums(l);
            let ids: [usize; 4] = std::array::from_fn(|i| v[i] as usize);
            let rays: Vec<P> = v[4..]
                .chunks(4)
                .map(|r| std::array::from_fn(|i| i128::from(r[i])))
                .collect();
            let mc = |w: W| ids.map(|i| i128::from(a.rows[&w][i]));
            let mut narrow = Set::new();
            let mut windows = vec![];
            for (&u, t) in &spec {
                let mut slopes = M::new();
                for (i, &q) in ids.iter().enumerate() {
                    for &(e, n) in &t[q] {
                        slopes.entry(e as i128).or_insert([0; 4])[i] = n as i128;
                    }
                }
                let size = slopes.values().fold([0; 4], |r, &z| sum(r, z, 1));
                for (&e, &row) in &slopes {
                    if pf(u) == 0 && e == 0 {
                        continue;
                    }
                    let outside = sum(size, row, -1);
                    windows.push((u, e, outside, size));
                }
            }
            let n = count;
            for i in 0..windows.len() {
                let (u, e, r, size1) = windows[i];
                for &(v, k, s, size2) in &windows[..=i] {
                    if u[0] % 2 != v[0] % 2 || pf(u) == 0 && pf(v) != 0 || pf(u) != 0 && pf(v) == 0
                    {
                        continue;
                    }
                    if pf(u) != 0 && e * pf(v) == k * pf(u) {
                        continue;
                    }
                    let total = sum(r, s, 1);
                    if !rays
                        .iter()
                        .any(|&p| dot(p, total) < dot(p, size1).min(dot(p, size2)))
                    {
                        continue;
                    }
                    let mut parts = [[0i128; 4]; 2];
                    for &w in &parents[&u] {
                        if !below(w, v) {
                            continue;
                        }
                        let par = (w.iter().sum::<i64>() / 2 % 2) as usize;
                        parts[par] = sum(parts[par], mc(w), 1);
                    }
                    for (j, &x) in parts.iter().enumerate() {
                        let q = sum(total, x, -1);
                        count += 1;
                        if rays.iter().any(|&p| dot(p, q) < 0) && narrow.insert(prim(q)) {
                            println!("  {u:?} {e} vs {v:?} {k} parity {j} {q:?}");
                            cuts += 1;
                        }
                    }
                }
            }
            lists += 1;
            println!(
                "{ids:?} windows {} tests {} new {}",
                windows.len(),
                count - n,
                narrow.len()
            );
        }
        println!("lists {lists} tests {count} new {cuts}");
    }
}
fn main() {
    four::run();
}
