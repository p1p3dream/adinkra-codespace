mod f {
    include!("ten_sparse.rs");
    fn spin7() {
        type V = [i64; 3];
        let spin: Vec<V> = (0..8)
            .map(|m| std::array::from_fn(|i| if m >> i & 1 == 0 { -1 } else { 1 }))
            .collect();
        let v: Vec<V> = spin.iter().copied().chain([[0; 3]]).collect();
        let s: Vec<V> = spin
            .iter()
            .copied()
            .chain([[0; 3]; 2])
            .chain((0..6).map(|j| {
                std::array::from_fn(move |i| {
                    if j / 2 == i {
                        if j % 2 == 0 {
                            2
                        } else {
                            -2
                        }
                    } else {
                        0
                    }
                })
            }))
            .collect();
        let plus = |x: V, y: V| std::array::from_fn(|i| x[i] + y[i]);
        let mul = |x: &[(V, i64)]| {
            let mut a = M::<V, i64>::new();
            for &(w, z) in x {
                *a.entry(w).or_default() += z
            }
            for i in 0..3 {
                for j in i..3 {
                    for k in if i == j { 0..=0 } else { -1..=1 } {
                        if i != j && k == 0 {
                            continue;
                        }
                        let mut r = [0; 3];
                        r[i] = -2;
                        if j != i {
                            r[j] = 2 * k;
                        }
                        for (w, z) in a.clone() {
                            *a.entry(plus(w, r)).or_default() -= z;
                        }
                    }
                }
            }
            [
                *a.get(&[4, 0, 0]).unwrap_or(&0),
                *a.get(&[2, 2, 0]).unwrap_or(&0),
            ]
        };
        let mut g4 = vec![];
        let mut g2 = vec![];
        let mut g3 = vec![];
        let mut h = vec![];
        let mut z = vec![];
        for (i, &x) in v.iter().enumerate() {
            for &u in &s {
                z.push((plus(u, x), 1));
                h.push((plus(u, x), -1));
                for &y in &v[i..] {
                    h.push((plus(plus(u, x), y), 1))
                }
            }
            for j in i + 1..9 {
                let y = plus(x, v[j]);
                g2.push((y, 1));
                for k in j + 1..9 {
                    let p = plus(y, v[k]);
                    g3.push((p, 1));
                    for &l in &v[k + 1..] {
                        g4.push((plus(p, l), 1))
                    }
                }
            }
        }
        for &u in &s {
            z.push((u, -1))
        }
        let ss: Vec<_> = s.iter().map(|&w| (w, 1)).collect();
        let got = [mul(&ss), mul(&z), mul(&h), mul(&g4), mul(&g2), mul(&g3)];
        assert_eq!(got[0], [0, 0]);
        assert_eq!(got[1], [0, 1]);
        assert_eq!(got[2][0], 0);
        assert_eq!(got[3][0], 1);
        assert_eq!(got[4][1], 1);
        assert_eq!(got[5][1], 1);
        println!("Spin7 [27,21] S Z 5111 G4 G2 G3: {got:?}");
    }
    pub fn run() {
        spin7();
        let a = data();
        let mut left = Set::new();
        let mut n = 0;
        for k in include_str!("ten_car_faces.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            if ![48, 49].contains(&k[0]) {
                assert!(left.insert(k.clone()));
                println!("pending {k:?}");
                continue;
            }
            let r = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|l| l.starts_with(&format!("list {k:?} ")))
                    .unwrap(),
            );
            assert_eq!(r.len() % 7, 0);
            let pure = k[0] == 49;
            let len = r.len() / 7 - 1;
            assert_eq!(len, if pure { 1 } else { 3 });
            for ray in r[7..].chunks_exact(7) {
                let t = ray[0];
                let g = ray[2] - t;
                if !pure {
                    assert_eq!(g, ray[3] - t);
                    assert!(g >= 0)
                }
                if pure {
                    assert_eq!(ray, [1; 7])
                }
                for (w, c) in &a.rows {
                    if w[0] < 13 {
                        continue;
                    }
                    let m = k
                        .iter()
                        .zip(ray)
                        .map(|(&i, &x)| x * c[i as usize])
                        .sum::<i64>();
                    let y = match w {
                        [14, 4, 2, 2, 0] if pure => t,
                        [14, 4, 2, 0, 0] if !pure => t,
                        [14, 2, 2, 0, 0] if !pure => g,
                        [13, 1, 1, 1, 1] if !pure => 2 * g,
                        [13, 3, 1, 1, 1] if !pure => g + ray[5],
                        [13, 3, 3, 1, 1] if !pure => g + t,
                        [13, 5, 1, 1, 1] if !pure => 2 * t,
                        [13, 3, 3, 3, 1] if pure => 2 * t,
                        [13, 5, 3, 1, 1] => t,
                        [13, 3, 1, 1, 1]
                        | [13, 3, 3, 1, 1]
                        | [13, 5, 1, 1, 1]
                        | [13, 5, 3, 3, 1]
                            if pure =>
                        {
                            t
                        }
                        _ => 0,
                    };
                    assert_eq!(m, y, "{k:?} {w:?}");
                }
            }
            if pure {
                let v = [
                    [3, 1, 1, 1],
                    [3, 3, 1, 1],
                    [3, 3, 3, 1],
                    [5, 1, 1, 1],
                    [5, 3, 1, 1],
                    [5, 3, 3, 1],
                ];
                let mut p = [0; 6];
                p[3] = 1;
                for step in 1..=3 {
                    p = v.map(|x| {
                        v.iter()
                            .zip(p)
                            .filter(|(y, _)| {
                                x.iter()
                                    .zip(*y)
                                    .map(|(a, b)| i64::abs(*a - *b))
                                    .sum::<i64>()
                                    <= 2
                            })
                            .map(|(_, c)| c)
                            .sum::<i64>()
                    });
                    assert_eq!(p[2], if step == 3 { 3 } else { 0 });
                    println!("distance step {step} paths {}", p[2])
                }
            }
            n += 1;
            println!(
                "{} {k:?} rays {len}",
                if pure { "cut" } else { "conditional g>0" }
            );
        }
        assert_eq!((n, left.len()), (2, 4));
        println!("pending count {}", left.len());
    }
}
fn main() {
    f::run()
}
