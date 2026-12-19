mod verify {
    include!("ten_sparse.rs");
    type V = [i128; 6];
    fn dp(u: V, v: V) -> i128 {
        (0..6).map(|i| u[i] * v[i]).sum()
    }
    fn det(v: &[V], cols: u32) -> i128 {
        if cols == 0 {
            return 1;
        }
        let mut s = 1;
        let mut a = 0;
        for i in 0..6 {
            if cols & (1 << i) != 0 {
                if v[0][i] != 0 {
                    a += s * v[0][i] * det(&v[1..], cols ^ (1 << i))
                }
                s = -s
            }
        }
        a
    }
    fn sieve(j: usize, y: V, cap: V, planes: &[Vec<V>], ct: &mut usize, leaf: &mut impl FnMut(V)) {
        if j == 6 {
            leaf(y);
            return;
        }
        for x in 1..=cap[j] {
            let mut v = y;
            v[j] = x;
            *ct += 1;
            assert!(*ct < 10_000_000);
            if planes[j].iter().all(|&p| dp(p, v) >= 0) {
                sieve(j + 1, v, cap, planes, ct, leaf)
            }
        }
    }
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let b = nums(l);
            let j = a.keys.binary_search(&label(&b)).unwrap();
            for q in b[5..].chunks_exact(6) {
                a.pf.entry(label(q)).or_insert([0; N])[j] = q[5];
            }
        }
        let mut count = [0; 3];
        for l in include_str!("ten_six_lattice.log").lines().take(75) {
            let p = nums(l);
            let ids: [usize; 6] = std::array::from_fn(|i| p[i] as usize);
            let row = |w: W| ids.map(|i| a.rows.get(&w).map_or(0, |v| i128::from(v[i])));
            let h = a.keys[ids[0]][0] + 8;
            if ids[0] == 27 || ids[0] == 77 {
                assert!((h == 13 && ids[1..3] == [15, 14]) || (h == 15 && ids[1..3] == [45, 44]));
                let t = [1, 0, 0, 0, 0, 0];
                let z = [1, 1, 0, 0, 0, 0];
                let mut spin = [1, 0, 1, 0, 0, 0];
                for i in 3..6 {
                    spin[i] = match (h, ids[i]) {
                        (13, 8) | (15, 28) => -1,
                        (15, 27) | (13, 7) => 1,
                        _ => 0,
                    }
                }
                let expected = M::from([
                    ([h, 1, 1, 1, 1], t),
                    ([h - 1, 0, 0, 0, 0], [1, -1, 1, 0, 0, 0]),
                    ([h - 1, 2, 0, 0, 0], [1, 1, -1, 0, 0, 0]),
                    ([h - 1, 2, 2, 0, 0], [1, -1, 1, 0, 0, 0]),
                    ([h - 1, 2, 2, 2, 0], z),
                    ([h - 1, 2, 2, 2, 2], t),
                    ([h - 2, 1, 1, 1, 1], spin),
                ]);
                for (&w, &x) in &expected {
                    assert_eq!(row(w), x)
                }
                for &w in a.rows.keys() {
                    if w[0] >= h - 1 && !expected.contains_key(&w) {
                        assert_eq!(row(w), [0; 6])
                    }
                }
                if ids == [27, 15, 14, 8, 7, 1] {
                    let b = nums(
                        include_str!("ten_six_hook.log")
                            .lines()
                            .find(|s| s.starts_with(&format!("open {ids:?} ")))
                            .unwrap(),
                    );
                    assert_eq!(a.cap[1], 8);
                    for r in b[6..].chunks_exact(6) {
                        assert!(r[0] + r[1] >= r[2]);
                        if r[0] + r[1] == r[2] {
                            assert!(r[5] >= 9 * r[0])
                        }
                    }
                    count[2] += 1;
                    println!("cap {ids:?} 9 > 8");
                    continue;
                }
                if !spin[3..].contains(&1) {
                    count[1] += 1;
                    println!("swap {ids:?}");
                    continue;
                }
            }
            if l.starts_with("pending ") {
                count[0] += 1;
                println!("pending {ids:?}");
                continue;
            }
            let b = nums(
                include_str!("ten_six_hook.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("open {ids:?} ")))
                    .unwrap(),
            );
            let rays: Vec<V> = b[6..]
                .chunks_exact(6)
                .map(|q| std::array::from_fn(|i| i128::from(q[i])))
                .collect();
            let mut vs = rays.clone();
            for i in 0..6 {
                vs.push(std::array::from_fn(|j| i128::from(i == j)))
            }
            assert!(vs.len() <= 18);
            let mut planes = vec![vec![]; 6];
            for mask in (1u32..(1 << vs.len())).filter(|s| s.count_ones() == 5) {
                let rows: Vec<V> = (0..vs.len())
                    .filter(|&j| mask >> j & 1 != 0)
                    .map(|j| vs[j])
                    .collect();
                let cov: V = std::array::from_fn(|i| {
                    if i % 2 == 0 {
                        det(&rows, 63 ^ (1 << i))
                    } else {
                        -det(&rows, 63 ^ (1 << i))
                    }
                });
                if let Some(n) = cov.iter().rposition(|&v| v != 0) {
                    for q in [cov, cov.map(|i| -i)] {
                        if rays.iter().all(|&r| dp(q, r) >= 0) {
                            planes[n].push(q)
                        }
                    }
                }
            }
            let mut failures = M::new();
            let mut ct = 0;
            sieve(
                0,
                [0; 6],
                ids.map(|i| a.cap[i].into()),
                &planes,
                &mut ct,
                &mut |y| {
                    let (&w, _) =
                        a.pf.iter()
                            .find(|&(&w, t)| {
                                dp(row(w), y) == 0 && dp(ids.map(|i| t[i] as i128), y) != 0
                            })
                            .expect("not excluded by absent parent");
                    assert!(w[4] > 0);
                    *failures.entry(w).or_insert(0u32) += 1;
                },
            );
            count[2] += 1;
            println!("integer {ids:?} prefixes {ct} absent {failures:?}");
        }
        assert_eq!(count, [62, 5, 8]);
        println!("pending swap integer {count:?}");
    }
}
fn main() {
    verify::run()
}
