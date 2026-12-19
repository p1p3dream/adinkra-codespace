include!("h_testlib.rs");
fn evals(a: &Grid, t: i64) -> Poly {
    a.iter().map(|v| eval(v, t)).collect()
}
fn main() {
    let data = data();
    let mut args = M::new();
    let mut tot = 0;
    let mut bad = 0;
    for (i, (_, s, g, _, _)) in data.values().enumerate() {
        if g.len() > 1 {
            args.insert(i, tr(g));
        }
        if s.len() > 1 {
            args.insert(166 + i, s.iter().map(|&x| vec![x]).collect());
        }
    }
    let mut seen = S::new();
    for i in 0..4 {
        for l in std::fs::read_to_string(format!("h-res{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("res "))
        {
            let d = nums(l);
            let (x, y) = (d[0] as usize, d[1] as usize);
            let (a, b) = (&args[&x], &args[&y]);
            assert!(seen.insert((x.min(y), x.max(y))));
            let deg = (a.len() - 1) * (b[0].len() - 1) + (b.len() - 1) * (a[0].len() - 1);
            assert_eq!(d[2], deg as i64);
            let z = 918225 + i * 442;
            let f = evals(a, z + 9973);
            let g = evals(b, z + 9973);
            let check = syl(&g, &f);
            let sign = if (a.len() - 1) * (b.len() - 1) % 2 == 1 {
                -1
            } else {
                1
            };
            assert_eq!(check, (sign * eval(&d[3..], z)).rem_euclid(P));
            tot += 1;
            if check != (sign * eval(&d[3..], z + 1)).rem_euclid(P) {
                bad += 1;
            }
        }
    }
    for &x in args.keys().filter(|&&x| x < 166) {
        for &y in args.keys() {
            if x != y % 166 {
                assert!(seen.contains(&(x.min(y), x.max(y))));
            }
        }
    }
    println!("Sylvester reverse {tot} shifted-grid mutations rejected {bad}");
    let a = &args[&1];
    let b = &args[&7];
    let degree = (a.len() - 1) * (b[0].len() - 1) + (b.len() - 1) * (a[0].len() - 1);
    let p = interp(
        (0..=degree)
            .map(|i| syl(&evals(a, i as i64), &evals(b, i as i64)))
            .collect(),
    );
    assert_eq!(degree + 1, p.len());
    for q in [a, b] {
        let n = q.len() - 1;
        let d = (2 * n - 1) * (q[0].len() - 1);
        let disc = interp(
            (0..=d)
                .map(|i| {
                    let f = evals(q, i as i64);
                    let df = (1..f.len())
                        .map(|j| j as i64 * f[j] % P)
                        .collect::<Vec<_>>();
                    syl(&f, &df)
                })
                .collect(),
        );
        assert_eq!(gcd(p.clone(), q[n].clone()), vec![1]);
        assert_eq!(gcd(p.clone(), disc), vec![1]);
        println!("pair projection degree {degree} s degree {n} leading and derivative gcd one");
    }
}
