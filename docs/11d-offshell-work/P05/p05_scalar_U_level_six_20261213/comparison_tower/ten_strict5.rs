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
    // Strict positivity of every coordinate plus homogeneous weak inequalities.
    // Eliminate one positive variable at a time. Every variable retained is positive.
    fn test(raw: &[P], strict: P) -> bool {
        let mut s = M::new();
        for &x in raw {
            if x.iter().any(|&v| v < 0) {
                s.insert(prim(x), false);
            }
        }
        if strict == [0; 5] {
            return false;
        }
        if strict.iter().any(|&v| v < 0) {
            s.insert(prim(strict), true);
        }
        for _ in 0..5 {
            if s.is_empty() {
                return true;
            }
            if s.keys().any(|x| x.iter().all(|&v| v <= 0)) {
                return false;
            }
            let k = (0..5)
                .min_by_key(|&i| {
                    let l = s.keys().filter(|x| x[i] < 0).count();
                    let h = s.keys().filter(|x| x[i] > 0).count();
                    if l + h > 0 {
                        l * (h + 1)
                    } else {
                        usize::MAX
                    }
                })
                .unwrap();
            let mut next = M::new();
            for (&x, &a) in &s {
                if x[k] == 0 {
                    *next.entry(x).or_insert(false) |= a;
                }
                if x[k] >= 0 {
                    continue;
                }
                let mut q = x;
                q[k] = 0;
                if q.iter().all(|&v| v <= 0) {
                    return false;
                }
                if q.iter().any(|&v| v < 0) {
                    next.insert(prim(q), true);
                }
                for (&y, &b) in &s {
                    if y[k] <= 0 {
                        continue;
                    }
                    let r = prim(std::array::from_fn(|j| x[j] * y[k] - y[j] * x[k]));
                    if r == [0; 5] && (a || b) {
                        return false;
                    }
                    if r.iter().any(|&v| v < 0) {
                        if r.iter().all(|&v| v <= 0) {
                            return false;
                        }
                        *next.entry(r).or_insert(false) |= a || b;
                    }
                }
            }
            s = next;
        }
        assert!(s.is_empty());
        true
    }
    fn feasible(raw: &[P]) -> bool {
        test(raw, [1; 5])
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
        let mut out = vec![];
        let mut counts = [0; 5];
        for l in include_str!("ten_five_clauses.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let z = nums(l);
            let ids: [usize; 5] = std::array::from_fn(|i| z[i] as usize);
            let n = a.keys[ids[0]][0];
            if ids.iter().all(|&j| a.keys[j][0] != n - 1) {
                continue;
            }
            let r = |v: &Row| ids.map(|i| v[i] as i128);
            let mut rules: Vec<_> = constraints(&a).iter().map(r).collect();
            if !feasible(&rules) {
                counts[0] += 1;
                continue;
            }
            let possible = |v: P, rules: &[P]| {
                let mut h = rules.to_vec();
                h.push(v.map(|x| -x));
                feasible(&h)
            };
            let mut mono = vec![];
            let mut lift = vec![];
            let mut by = M::<W, Vec<(W, M<i128, P>)>>::new();
            for (&u, t) in &spec {
                let mut es = M::new();
                for (i, &id) in ids.iter().enumerate() {
                    for &(j, m) in &t[id] {
                        es.entry(j as i128).or_insert([0i128; 5])[i] = m as i128;
                    }
                }
                if es.is_empty() {
                    continue;
                }
                for (&w, v) in &a.rows {
                    let d = r(v);
                    if d == [0; 5] || !below(w, u) {
                        continue;
                    }
                    by.entry(w).or_default().push((u, es.clone()));
                }
            }
            for (&w, list) in &by {
                let d = r(&a.rows[&w]);
                let price = a.pf.get(&w).map_or([0; 5], r);
                for (u, es) in list {
                    if es.len() != 1 {
                        continue;
                    }
                    let slope = *es.keys().next().unwrap();
                    let e = std::array::from_fn(|i| pf(*u) * price[i] - slope * scale(*u) * d[i]);
                    mono.extend([e, e.map(|x| -x)]);
                    if pf(*u) == 0 {
                        continue;
                    }
                    for (v, degs) in list {
                        for j in degs.keys() {
                            if j * pf(*u) == slope * pf(*v) {
                                continue;
                            }
                            let mut ok = d.map(|x| -x);
                            for (k, s) in degs {
                                if j != k {
                                    ok = sum(ok, *s, 1);
                                }
                            }
                            lift.push(ok);
                        }
                    }
                }
            }
            rules.extend(mono);
            if !feasible(&rules) {
                counts[1] += 1;
                continue;
            }
            rules.extend(lift);
            if !feasible(&rules) {
                counts[2] += 1;
                continue;
            }
            let m = NAMES.map(|w| r(&a.rows[&w]));
            let mut cool = true;
            while cool && feasible(&rules) {
                cool = false;
                let mut eq = vec![];
                for (&w, t) in &a.pf {
                    let v = r(t);
                    if v != [0; 5] && !test(&rules, r(&a.rows[&w])) {
                        eq.push(v);
                    }
                }
                if !test(&rules, m[1]) && !test(&rules, sum(m[6], m[0], -1)) {
                    eq.push(sum(r(&a.cost), m[0], -11));
                }
                if [0, 2, 5].iter().all(|&j| !test(&rules, m[j]))
                    && !test(&rules, sum(m[6], m[1], -1))
                {
                    eq.push(sum(r(&a.cost), m[1], 9));
                    rules.extend([sum(m[3], m[1], -1), sum(sum(m[3], m[4], 1), m[1], -3)]);
                }
                for v in eq {
                    if !rules.contains(&v) || !rules.contains(&v.map(|i| -i)) {
                        cool = true;
                        rules.extend([v, v.map(|i| -i)]);
                    }
                }
            }
            if !feasible(&rules) || !test(&rules, sum(m[8], m[9], 1)) {
                counts[3] += 1;
                continue;
            }
            counts[4] += 1;
            // Independent inverse by alternating adjacent differences, not triangular subtraction.
            type B = [i64; 4];
            let scalar = [0; 4];
            let s = [1; 4];
            let z = [3, 1, 1, 1];
            let w = [3, 3, 1, 1];
            let g = |j: usize| -> B { std::array::from_fn(|k| 2 * i64::from(k < j)) };
            let price = |q: B, height: i64| {
                ids.map(|i| {
                    let y = a.keys[i];
                    if y[0] != height {
                        return 0i128;
                    }
                    let mut val = 0;
                    for k in 0..16usize {
                        let m: B = std::array::from_fn(|l| {
                            q[l] + 2 * ((k >> l & 1) as i64) + 6 - 2 * l as i64
                        });
                        let mut sorted = m;
                        sorted.sort_unstable_by(|a, b| b.cmp(a));
                        if sorted.windows(2).any(|r| r[0] == r[1]) {
                            continue;
                        }
                        if (0..4).any(|l| sorted[l] != y[l + 1] + 6 - 2 * l as i64) {
                            continue;
                        }
                        let inv = (0..4)
                            .map(|j| (0..j).filter(|&k| m[k] < m[j]).count())
                            .sum::<usize>();
                        val += (-1i128).pow(inv as u32 + k.count_ones());
                    }
                    val
                })
            };
            let top = |q| price(q, n);
            let extra = |q| price(q, n - 1);
            let p = |q: B| {
                let mut y = [0; 5];
                for k in 0..16 {
                    let a: B = std::array::from_fn(|i| q[i] + if k >> i & 1 == 0 { 1 } else { -1 });
                    if a[3] >= 0 && a.windows(2).all(|r| r[0] >= r[1]) {
                        y = sum(y, top(a), 1)
                    }
                }
                y
            };
            let u = |q| sum(p(q), extra(q), 1);
            rules.push(sum(u(s), top(scalar), -2));
            let mut l = [[0; 5]; 5];
            for j in 0..=4 {
                let mut bound = sum(u(g(j)), u(g((j + 1).min(4))), 1);
                for &t in &[s, z, w][..(j + 1).min(3)] {
                    bound = sum(bound, top(t), -2);
                }
                rules.push(bound);
                if j >= 2 {
                    let mut y = g(j);
                    y[0] = 4;
                    l[j] = sum(
                        sum(sum(top(s), top(z), 1), top(w), 1).map(|x| x * 2),
                        sum(u(g(j)), u(y), 1),
                        -1,
                    );
                }
            }
            rules.push(sum(sum(l[3], l[4], 2), top(s), -2).map(|v| -v));
            rules.push(sum(sum(sum(l[2], l[3], 1), l[4], 1), top(s), -2).map(|v| -v));
            for q in include_str!("ten_global_cuts.log")
                .lines()
                .filter(|q| q.starts_with("price "))
            {
                let v = nums(q);
                rules.push(ids.map(|i| v[i] as i128));
            }
            if feasible(&rules) {
                out.push(ids)
            }
        }
        println!("stages {counts:?}");
        let target = include_str!("ten_five_mixed.log")
            .lines()
            .filter(|s| s.starts_with("open "))
            .map(|s| {
                let v = nums(s);
                std::array::from_fn(|i| v[i] as usize)
            })
            .collect::<Vec<_>>();
        for i in &out {
            println!("left {i:?}")
        }
        assert_eq!(out, target);
        println!("matches {} supports", out.len());
    }
}
fn main() {
    four::run()
}
