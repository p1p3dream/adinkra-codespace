mod t {
    include!("ten_sparse.rs");
    type P = [i128; 3];
    fn dot(x: P, y: P) -> i128 {
        x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
    }
    fn cross(x: P, y: P) -> P {
        std::array::from_fn(|j| x[(j + 1) % 3] * y[(j + 2) % 3] - x[(j + 2) % 3] * y[(j + 1) % 3])
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn solve(r: &Set<P>) -> Set<P> {
        let mut z = Set::new();
        for &x in r {
            for &y in r {
                let v = cross(x, y);
                if v.iter().any(|&n| n < 0) || v == [0; 3] {
                    continue;
                }
                let g = v.iter().copied().fold(0, gcd);
                let q = v.map(|n| n / g);
                if !z.contains(&q) && r.iter().all(|&u| dot(u, q) >= 0) {
                    z.insert(q);
                }
            }
        }
        z
    }
    pub fn audit() {
        let a = data();
        let m = NAMES.map(|w| a.rows[&w]);
        let mut count = [0; 4];
        let mut left = Set::new();
        for l in include_str!("ten_sparse.log")
            .lines()
            .filter(|s| s.starts_with("3 "))
        {
            let v = nums(l);
            let ids = [v[1] as usize, v[2] as usize, v[3] as usize];
            let restrict = |r: &Row| ids.map(|i| r[i] as i128);
            let mut r: Set<_> = constraints(&a)
                .iter()
                .map(restrict)
                .filter(|x| x.iter().any(|&n| n < 0))
                .collect();
            r.extend([[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
            let mut phase = 0;
            loop {
                let rays = solve(&r);
                let vanishes = |x: P| rays.iter().all(|&q| dot(x, q) == 0);
                if (0..3).any(|i| rays.iter().all(|v| v[i] == 0))
                    || vanishes(restrict(&m[8])) && vanishes(restrict(&m[9]))
                {
                    break;
                }
                let mut eq = None;
                for (w, t) in &a.pf {
                    if vanishes(restrict(&a.rows[w])) && !vanishes(restrict(t)) {
                        eq = Some(restrict(t));
                        phase = 1;
                        break;
                    }
                }
                if eq.is_none()
                    && vanishes(restrict(&m[1]))
                    && vanishes(restrict(&diff(m[6], m[0])))
                {
                    let d = restrict(&diff(a.cost, m[0].map(|x| x * 11)));
                    if !vanishes(d) {
                        eq = Some(d);
                        phase = 2;
                    }
                }
                if let Some(x) = eq {
                    let g = x.iter().copied().fold(0, gcd);
                    r.insert(x.map(|t| t / g));
                    r.insert(x.map(|t| -t / g));
                } else {
                    left.insert(ids);
                    phase = 3;
                    println!("{ids:?} {rays:?}");
                    break;
                }
            }
            count[phase] += 1;
        }
        println!("ordinary, absent-parent, scalar, remaining: {count:?}");
        assert_eq!(
            left,
            Set::from([[7, 1, 0], [7, 3, 1], [9, 8, 7], [27, 7, 1], [28, 27, 8]])
        );
    }
}
fn main() {
    t::audit();
}
