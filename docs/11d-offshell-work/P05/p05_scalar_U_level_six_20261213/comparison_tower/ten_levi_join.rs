mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let v = nums(l);
            let i = a.keys.binary_search(&label(&v)).unwrap();
            for c in v[5..].chunks_exact(6) {
                let w = label(c);
                assert!(w[4] > 0 && w[4] % 2 == 0);
                a.pf.entry(w).or_insert([0; N])[i] = c[5];
            }
        }
        let mut stats = M::<Vec<i64>, [usize; 2]>::new();
        for l in include_str!("ten_levi_lattice.log").lines() {
            if l.starts_with("summary") {
                let v = nums(l);
                assert_eq!(stats.entry(v[..7].to_vec()).or_default()[0], v[11] as usize);
                continue;
            }
            if !l.starts_with("feasible") {
                continue;
            }
            let v = nums(l);
            assert_eq!(v.len(), 24);
            let k = &v[..7];
            let x = &v[7..14];
            let e = stats.entry(k.to_vec()).or_default();
            e[0] += 1;
            let dot = |z: &Row| {
                k.iter()
                    .zip(x)
                    .map(|(&i, &c)| i128::from(z[i as usize]) * i128::from(c))
                    .sum::<i128>()
            };
            if a.pf
                .iter()
                .filter(|(w, _)| w[4] % 2 == 0)
                .any(|(w, z)| dot(z) != 0 && a.rows.get(w).map_or(0, dot) == 0)
            {
                continue;
            }
            e[1] += 1;
            if e[1] <= 1 {
                println!("first {k:?} {x:?}");
            }
        }
        let mut rest = 0;
        let mut seen = Set::new();
        let mut c = [0; 3];
        for l in include_str!("ten_marked_form.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let k = nums(l);
            assert!(seen.insert(k.clone()));
            if let Some(&[n, j]) = stats.get(&k) {
                println!("counts {k:?} {n} {j}");
                if j == 0 {
                    if n == 0 {
                        assert!(include_str!("ten_levi_direct.log")
                            .lines()
                            .any(|l| l.starts_with(&format!("bounded {k:?} "))
                                && l.ends_with("None")));
                        c[0] += 1
                    } else {
                        c[1] += 1
                    }
                    continue;
                }
            }
            if k[0] == 46 {
                assert!(k[..5] == [46, 45, 30, 29, 28] || k[..6] == [46, 45, 44, 30, 29, 10]);
                for &i in &k {
                    for (&w, z) in &a.rows {
                        if w[0] < 13 {
                            continue;
                        }
                        let b = |j| i64::from(i == j);
                        let d = b(46) - b(45) + b(44);
                        assert_eq!(
                            z[i as usize],
                            match w {
                                [14, 0, 0, 0, 0] | [14, 2, 2, 0, 0] => d,
                                [14, 2, 0, 0, 0] => -d,
                                [14, 2, 2, 2, 0] => b(45) - b(46),
                                [14, 2, 2, 2, 2] => b(46),
                                [13, 1, 1, 1, 1] => b(46) + b(44) + b(29) - b(28) - b(30),
                                [13, 3, 1, 1, 1] => b(45) - b(29) + b(28) + b(30),
                                [13, 3, 3, 1, 1] => b(46) + b(44) + b(29) - b(30),
                                [13, 3, 3, 3, 1] => b(45) + b(30),
                                [13, 3, 3, 3, 3] => b(46),
                                _ => 0,
                            }
                        );
                    }
                }
                println!("four {k:?}");
                c[2] += 1;
                continue;
            }
            rest += 1;
            println!("pending {k:?}");
        }
        assert_eq!(stats.len(), 20);
        assert_eq!(seen.len(), 64);
        println!("cuts {c:?} pending {rest}");
    }
}
fn main() {
    f::run()
}
