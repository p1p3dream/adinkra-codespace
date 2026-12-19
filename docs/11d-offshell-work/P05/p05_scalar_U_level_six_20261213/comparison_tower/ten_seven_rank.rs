mod four {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn dot(x: P, y: P) -> i128 {
        (0..7).map(|j| x[j] * y[j]).sum()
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
            let v: Vec<_> = (0..7).map(unit).collect();
            Self { v: v.clone(), h: v }
        }
        fn cut(&mut self, c: P) {
            if c.iter().all(|&x| x >= 0) {
                return;
            }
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
                    // Common active normals must span the codimension-five annihilator.
                    let mut rows = Vec::<(usize, P)>::new();
                    for &r in &self.h {
                        if dot(r, x) != 0 || dot(r, y) != 0 {
                            continue;
                        }
                        let mut z = r;
                        for &(k, a) in &rows {
                            let p = z[k];
                            if p != 0 {
                                z = prim(std::array::from_fn(|j| z[j] * a[k] - p * a[j]));
                            }
                        }
                        if let Some(k) = z.iter().position(|&v| v != 0) {
                            rows.push((k, z));
                            if rows.len() == 5 {
                                break;
                            }
                        }
                    }
                    let edge = rows.len() == 5;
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
            (0..7).any(|i| self.zero(unit(i)))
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
        for (&u, sp) in &spec {
            let mut size = [0; N];
            let mut signed = [0i128; N];
            for w in &parents[&u] {
                for i in 0..N {
                    size[i] += a.rows[w][i];
                }
                if let Some(t) = a.pf.get(w) {
                    for i in 0..N {
                        signed[i] += pf(u) * (t[i] as i128);
                    }
                }
            }
            for i in 0..N {
                assert_eq!(size[i], sp[i].iter().map(|v| v.1).sum::<i64>());
                assert_eq!(
                    signed[i],
                    scale(u) * sp[i].iter().map(|v| (v.1 * v.0) as i128).sum::<i128>()
                );
            }
        }
        println!(
            "{} stabilizer types with ordinary and slope controls on all 166",
            spec.len()
        );
        let mut no_neighbour = 0;
        let mut stat = [0usize; 5];
        let initial = constraints(&a);
        let args: Vec<String> = std::env::args().collect();
        let id = args[2].parse::<usize>().unwrap();
        let splits = 4;
        assert!(id < splits);
        let lists = std::fs::read(&args[1]).unwrap();
        assert_eq!(lists.len(), 737696 * 7);
        let mut count = 0;
        for (index, entry) in lists.chunks_exact(7).enumerate() {
            if index % splits != id {
                continue;
            }
            count += 1;
            if count % 10000 == 0 {
                eprintln!("shard {id} at {count} {stat:?}");
            }
            let ids: [usize; 7] = std::array::from_fn(|i| entry[i] as usize);
            assert!(ids.windows(2).all(|w| w[0] > w[1]));
            let r = |v: &Row| ids.map(|i| v[i] as i128);
            let mc = |w: W| r(&a.rows[&w]);
            let m = NAMES.map(mc);
            let trace = |w: W| a.pf.get(&w).map_or([0; 7], r);
            let mut b = Poly::new();
            let n = a.keys[ids[0]][0];
            if !ids.iter().any(|&j| a.keys[j][0] == n - 1) {
                no_neighbour += 1;
                continue;
            }
            let mut stage = 0;
            for z in &initial {
                b.cut(r(z));
                if b.dead() {
                    break;
                }
            }
            let valid = |b: &Poly| !b.dead() && !b.zero(sum(m[8], m[9], 1));
            if !valid(&b) {
                stat[0] += 1;
                continue;
            }
            let mut axes = M::new();
            let mut fixed = vec![];
            for (&u, sp) in &spec {
                let mut e = M::<i64, P>::new();
                for (i, &j) in ids.iter().enumerate() {
                    for &(k, n) in &sp[j] {
                        e.entry(k).or_default()[i] += n as i128;
                    }
                }
                if e.is_empty() {
                    continue;
                }
                if e.len() == 1 {
                    let k = *e.keys().next().unwrap() as i128;
                    for &w in &parents[&u] {
                        let g = mc(w);
                        if g == [0; 7] {
                            continue;
                        }
                        b.eq(std::array::from_fn(|i| {
                            pf(u) * trace(w)[i] - scale(u) * k * g[i]
                        }));
                        if pf(u) != 0 {
                            fixed.push((w, u, k));
                        } else {
                            assert_eq!(k, 0);
                        }
                    }
                }
                axes.insert(u, e);
            }
            if !valid(&b) {
                stat[1] += 1;
                continue;
            }
            // A pure slope at u fixes the parent matrix at every other branch v.
            for &(w, u, k) in &fixed {
                for (&v, e) in &axes {
                    if !below(w, v) {
                        continue;
                    }
                    let size = e.values().fold([0; 7], |x, &y| sum(x, y, 1));
                    for (&j, &row) in e {
                        if k * pf(v) != i128::from(j) * pf(u) {
                            b.cut(sum(sum(size, row, -1), mc(w), -1));
                        }
                    }
                }
            }
            if !valid(&b) {
                stat[2] += 1;
                continue;
            }
            loop {
                let mark = b.h.len();
                for (&w, t) in &a.pf {
                    if b.zero(mc(w)) {
                        b.eq(r(t));
                    }
                }
                if b.zero(m[1]) && b.zero(sum(m[6], m[0], -1)) {
                    b.eq(sum(r(&a.cost), m[0], -11));
                }
                if [0, 2, 5].iter().all(|&j| b.zero(m[j])) && b.zero(sum(m[6], m[1], -1)) {
                    b.eq(sum(r(&a.cost), m[1], 9));
                    b.cut(sum(m[3], m[1], -1));
                    b.cut(sum(sum(m[3], m[4], 1), m[1], -3));
                }
                if b.h.len() == mark || !valid(&b) {
                    break;
                }
            }
            if !valid(&b) {
                stat[3] += 1;
                continue;
            }
            stat[4] += 1;
            for &v in &b.v {
                assert!(b.h.iter().all(|&q| dot(v, q) >= 0));
            }
            println!("list {ids:?} {:?}", b.v);
        }
        assert_eq!(no_neighbour + stat.iter().sum::<usize>(), count);
        assert_eq!(count, 184424);
        println!("without neighbour {no_neighbour}; ordinary, single, transfer, conditional, pending {stat:?}");
    }
}
fn main() {
    four::run();
}
