mod four {
    include!("ten_sparse.rs");
    type P = [i128; 5];
    fn dot(x: P, y: P) -> i128 {
        (0..5).map(|j| x[j] * y[j]).sum()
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
            let v: Vec<_> = (0..5).map(unit).collect();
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
                    // Common active normals must span the codimension-three annihilator.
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
                            if rows.len() == 3 {
                                break;
                            }
                        }
                    }
                    let edge = rows.len() == 3;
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
            (0..5).any(|i| self.zero(unit(i)))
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
    type B = [i64; 4];
    type R = M<B, i64>;
    fn res(y: B) -> R {
        let mut z = R::new();
        for i in (y[1]..=y[0]).step_by(2) {
            for j in (y[2]..=y[1]).step_by(2) {
                for k in (y[3]..=y[2]).step_by(2) {
                    for l in (-y[3]..=y[3]).step_by(2) {
                        z.insert([i, j, k, l], 1);
                    }
                }
            }
        }
        z
    }
    fn add(z: &mut R, y: R, n: i64) {
        for (k, v) in y {
            *z.entry(k).or_default() += v * n
        }
        z.retain(|_, x| *x != 0)
    }
    fn lift(x: W) -> R {
        let t: B = x[1..].try_into().unwrap();
        let mut left = R::from([(t, 1)]);
        let mut u = t;
        u[3] *= -1;
        left.insert(u, 1);
        let mut z = R::new();
        while let Some((&w, &n)) = left.last_key_value() {
            assert!(w[3] >= 0);
            z.insert(w, n);
            add(&mut left, res(w), -n);
        }
        z
    }
    fn g(j: usize) -> B {
        std::array::from_fn(|i| if i < j { 2 } else { 0 })
    }
    fn h(j: usize) -> B {
        let mut y = g(j);
        y[0] = 4;
        y
    }
    fn spin(t: B) -> Set<B> {
        (0..16)
            .map(|i| std::array::from_fn(|j| t[j] + if i >> j & 1 == 1 { 1 } else { -1 }))
            .filter(|w: &B| w[3] >= 0 && w.windows(2).all(|p| p[0] >= p[1]))
            .collect()
    }
    fn main2() {
        let a = data();
        let mut tot = 0;
        for line in include_str!("ten_five_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let o = nums(line);
            let ids: [usize; 5] = std::array::from_fn(|i| o[i] as usize);
            let n = a.keys[ids[0]][0];
            let rays: Vec<P> = o[5..]
                .chunks_exact(5)
                .map(|x| std::array::from_fn(|j| i128::from(x[j])))
                .collect();
            let mut b = Poly::new();
            let mut eq = Vec::<P>::new();
            let top = ids.map(|i| {
                if a.keys[i][0] == n {
                    lift(a.keys[i])
                } else {
                    R::new()
                }
            });
            let extra = ids.map(|i| {
                if a.keys[i][0] == n - 1 {
                    lift(a.keys[i])
                } else {
                    R::new()
                }
            });
            let face = top.clone().map(|r| {
                let mut z = R::new();
                for (w, m) in r {
                    for j in spin(w) {
                        *z.entry(j).or_default() += m
                    }
                }
                z
            });
            let val =
                |x: &[R; 5], u: B| std::array::from_fn(|k| i128::from(*x[k].get(&u).unwrap_or(&0)));
            let p = |u| val(&face, u);
            let t = |u| val(&top, u);
            let d = |u| val(&extra, u);
            for row in &top {
                for &u in row.keys() {
                    eq.push(t(u))
                }
            }
            let s = [1; 4];
            let z = [3, 1, 1, 1];
            let w = [3, 3, 1, 1];
            eq.push(sum(sum(p(s), d(s), 1), t(g(0)), -2));
            let all: B = [1; 4];
            for j in 0..=4 {
                let k = (j + 1).min(4);
                let mut cap = sum(sum(p(g(j)), d(g(j)), 1), sum(p(g(k)), d(g(k)), 1), 1);
                for (r, l) in [(0, s), (1, z), (2, w)] {
                    if j >= r {
                        cap = sum(cap, t(l), -2)
                    }
                }
                eq.push(cap);
            }
            let mut lower = [[0; 5]; 5];
            for j in 2..=4 {
                let r = sum(t(z), t(w), 1);
                // Project both kernels to the complementary top copies, using the hook constraint.
                let u = sum(sum(sum(t(s), p(g(j)), -1), t(s), 1), d(g(j)), -1);
                lower[j] = sum(sum(sum(u, r, 2), d(h(j)), -1), p(h(j)), -1);
            }
            eq.push(sum(
                sum(sum(t(s), lower[4], -1), sum(t(s), lower[4], -1), 1),
                lower[3],
                -1,
            ));
            eq.push(sum(
                sum(sum(sum(t(s), t(s), 1), lower[2], -1), lower[3], -1),
                lower[4],
                -1,
            ));
            for l in include_str!("ten_global_cuts.log")
                .lines()
                .filter(|l| l.starts_with("price "))
            {
                let u = nums(l);
                assert_eq!(u.len(), 166);
                eq.push(ids.map(|j| i128::from(u[j])));
            }
            // Intersect on coefficients of the given rays, using all crossing pairs.
            let mut kept = rays;
            for row in eq {
                let mut v = Set::new();
                for &x in &kept {
                    let dx = dot(x, row);
                    if dx < 0 {
                        continue;
                    }
                    v.insert(x);
                    if dx > 0 {
                        for &y in &kept {
                            let dy = dot(y, row);
                            if dy < 0 {
                                v.insert(prim(std::array::from_fn(|i| dx * y[i] - dy * x[i])));
                            }
                        }
                    }
                }
                kept = v.into_iter().collect();
            }
            if (0..5).any(|i| kept.iter().all(|x| x[i] == 0)) {
                continue;
            }
            tot += 1;
            println!("open {ids:?} {kept:?}");
        }
        println!("pending {tot}");
    }
    pub fn execute() {
        main2()
    }
}
fn main() {
    four::execute()
}
