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
    // Polar of each projected cone. Split off free directions first.
    fn polar(rays: &[P], n: usize) -> Vec<P> {
        let mut lines: Vec<_> = (0..n).map(unit).collect();
        let mut cuts: Vec<P> = vec![];
        let mut used = vec![];
        for &q in rays {
            if let Some(j) = lines.iter().position(|&x| dot(x, q) != 0) {
                let mut p = lines.swap_remove(j);
                if dot(p, q) < 0 {
                    p = p.map(|x| -x)
                }
                let c = dot(p, q);
                for x in lines.iter_mut().chain(cuts.iter_mut()) {
                    let v = dot(*x, q);
                    *x = prim(std::array::from_fn(|j| c * x[j] - v * p[j]));
                }
                cuts.push(p);
            } else if cuts.iter().any(|&x| dot(x, q) < 0) {
                let mut r = Set::new();
                for &x in &cuts {
                    let f = dot(x, q);
                    if f < 0 {
                        continue;
                    }
                    r.insert(x);
                    if f == 0 {
                        continue;
                    }
                    for &y in &cuts {
                        let g = dot(y, q);
                        if g >= 0 {
                            continue;
                        }
                        // Keep adjacent pairs only: no third ray in their common face.
                        if cuts.iter().any(|&z| {
                            z != x
                                && z != y
                                && used
                                    .iter()
                                    .all(|&h| dot(h, x) != 0 || dot(h, y) != 0 || dot(h, z) == 0)
                        }) {
                            continue;
                        }
                        r.insert(prim(std::array::from_fn(|j| f * y[j] - g * x[j])));
                    }
                }
                cuts = r.into_iter().collect();
            }
            used.push(q);
        }
        for p in lines {
            cuts.push(p);
            cuts.push(p.map(|i| -i))
        }
        for &x in rays {
            for &y in &cuts {
                assert!(dot(x, y) >= 0)
            }
        }
        cuts
    }
    // Orthogonal spinor and hook constraints for remaining supports. Rays are nonnegative in these coordinates.
    fn rows(a: &Table, id: [usize; 7]) -> Vec<(&'static str, P)> {
        let m = 8 + a.keys[id[0]][0];
        let val = |n: i64, t: [i64; 4]| {
            a.rows
                .get(&[n, t[0], t[1], t[2], t[3]])
                .map_or([0; 7], |c| id.map(|k| c[k] as i128))
        };
        let u = |r: usize| val(m - 1, std::array::from_fn(|i| if i < r { 2 } else { 0 }));
        let h = |r: usize| {
            val(
                m - 1,
                std::array::from_fn(|i| {
                    if i == 0 {
                        4
                    } else if i < r {
                        2
                    } else {
                        0
                    }
                }),
            )
        };
        let t = |r: usize| val(m, std::array::from_fn(|i| if i < r { 3 } else { 1 }));
        let s = t(0);
        let z = t(1);
        let twice = s.map(|x| 2 * x);
        let mut eq = Vec::new();
        let mut seen = Set::new();
        let mut put = |name, row: P| {
            if row.iter().any(|&x| x < 0) && seen.insert(prim(row)) {
                eq.push((name, prim(row)))
            }
        };
        let mut lower = vec![];
        let mut c = [0; 7];
        for j in 0..=4 {
            let plain = sum(twice, u(j), -1);
            let mut options = vec![[0; 7], plain];
            if j > 0 {
                c = sum(c, t(j), 1);
                options.push(sum(sum(plain, c, 2), h(j), -1));
            }
            lower.push(options);
        }
        // Heat of the full G4 loop, and price of Z-only hook intersections
        let d = sum(sum(u(4), s, -1), c, -1);
        put("loop", d);
        let mut price = sum(d, z, -1);
        for j in 1..=4 {
            price = sum(price, sum(h(j), z, -1), if j == 1 { 1 } else { 2 });
        }
        put("hook", price);
        for &b in &lower[2] {
            if m >= 11 {
                put("dual2", sum(s, b, -1));
            }
            for &g in &lower[3] {
                if m >= 11 {
                    for &f in &lower[1] {
                        put("combined", sum(sum(sum(twice, b, -2), g, -1), f, -1));
                    }
                }
                for &l in &lower[4] {
                    put("direct", sum(sum(sum(twice, b, -1), g, -1), l, -1));
                    put("transfer", sum(sum(twice, g, -1), l, -2));
                }
            }
        }
        for &b in &lower[0] {
            for &f in &lower[1] {
                put("01", sum(sum(twice, b, -1), f, -1));
            }
            for &f in &lower[4] {
                put("04", sum(sum(twice, b, -1), f, -1));
            }
        }
        eq
    }
    pub fn execute() {
        let a = data();
        let pending: Set<Vec<i64>> = include_str!("ten_seven_extension.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(nums)
            .collect();
        let mut counts = M::new();
        let mut used = 0;
        let mut n = 0;
        let mut smaller = 0;
        for l in include_str!("ten_seven_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let v = nums(l);
            if !pending.contains(&v[..7]) {
                continue;
            }
            let id = std::array::from_fn(|k| v[k] as usize);
            let mut rays: Vec<P> = v[7..]
                .chunks_exact(7)
                .map(|r| std::array::from_fn(|k| i128::from(r[k])))
                .collect();
            let eq = rows(&a, id);
            let mut tag = "pending";
            let mut b = Poly {
                v: Vec::new(),
                h: Vec::new(),
            };
            let mut hit = [0; 7];
            for (kind, row) in eq {
                if b.h.is_empty() {
                    if rays.iter().all(|&r| dot(r, row) >= 0) {
                        continue;
                    }
                    if (0..7).any(|j| {
                        rays.iter()
                            .all(|&r| dot(r, row) < 0 || dot(r, row) == 0 && r[j] == 0)
                    }) {
                        tag = kind;
                        hit = row;
                        break;
                    }
                    rays.sort_by_key(|r| r.iter().sum::<i128>());
                    b.h = polar(&rays, 7);
                    b.v = std::mem::take(&mut rays);
                    used += 1;
                }
                b.cut(row);
                if b.dead() {
                    tag = kind;
                    hit = row;
                    break;
                }
            }
            if tag == "pending" {
                if b.h.is_empty() {
                    println!("same {id:?}");
                } else {
                    smaller += 1;
                    for &r in &b.v {
                        assert!(b.h.iter().all(|&w| dot(r, w) >= 0));
                    }
                    println!("narrow {id:?} {:?}", b.v);
                }
            } else {
                println!("cut {id:?} {tag} last {hit:?}");
            }
            *counts.entry(tag).or_insert(0) += 1;
            n += 1;
            if n % 500 == 0 {
                eprintln!("{n} supports, {used} polar");
            }
        }
        assert_eq!(n, 6620);
        println!("verdicts {counts:?} polar {used} narrowed {smaller}");
    }
}
fn main() {
    four::execute()
}
