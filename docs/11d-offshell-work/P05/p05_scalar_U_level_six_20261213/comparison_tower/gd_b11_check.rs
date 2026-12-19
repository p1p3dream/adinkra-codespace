include!("gd_linear.rs");
fn main() {
    let log = std::fs::read_to_string("gd_b11_source.log").unwrap();
    let mut z = V::new();
    for l in log.lines().filter(|l| l.contains(" -> ")) {
        let (a, b) = l.split_once(" -> ").unwrap();
        let mut x = 0usize;
        for i in a.trim().trim_matches(&['[', ']'][..]).split(", ") {
            let m: usize = i.parse().unwrap();
            assert!(x < 1usize << m);
            x += 1usize << m;
        }
        assert_eq!(x.count_ones(), 5);
        assert_eq!(ext(x), [3; 5]);
        assert!(z.insert(x, b.parse().unwrap()).is_none());
    }
    assert_eq!(z.len(), 11);
    let all = (1usize << 15) | (1 << 23) | (1 << 27) | (1 << 29) | (1 << 30);
    assert_eq!(z[&all], -120);
    for j in 0..5 {
        assert!(apply(&z, |m| tr(m, j, None)).is_empty())
    }
    z.remove(&all);
    assert!(!(0..5).all(|j| apply(&z, |m| tr(m, j, None)).is_empty()));
    // In the opposite chart, independently solve only the PRV weights for I and the vector.
    let mut poses = vec![];
    for i in 0..32 {
        for j in 0..i {
            for l in 0..j {
                for r in 0..l {
                    let m = (1 << i) | (1 << j) | (1 << l) | (1 << r);
                    if ext(m) == [0, -2, -2, -2, -2] {
                        poses.push(m)
                    }
                }
            }
        }
    }
    let (sol, n) = sparse(&poses, |m, j| tr(m, [0, 6, 7, 8, 9][j], None));
    assert_eq!(sol.len(), 2);
    let g = vector();
    let mut cnt = 0;
    for v in sol {
        // Recover the other ten components by descent at the vector argument.
        let mut b = Map::from([(10usize, v)]);
        for _ in 0..10 {
            let (&i, x) = b.last_key_value().unwrap();
            let _ = (i, x);
            let mut next = None;
            'outer: for (&i, x) in &b {
                for j in 5..10 {
                    for t in 1..=11 {
                        if !b.contains_key(&t) {
                            if let Some(&a) = g.act[j][t - 1].get(&(i - 1)) {
                                let mut d = apply(x, |m| tr(m, j, None));
                                scale(&mut d, -inv(a));
                                next = Some((t, d));
                                break 'outer;
                            }
                        }
                    }
                }
            }
            let (t, d) = next.unwrap();
            b.insert(t, d);
        }
        let mut y = V::new();
        for (i, x) in b {
            for (m, n) in x {
                inc(&mut y, (i << 32) | m, n)
            }
        }
        for j in 5..10 {
            assert!(apply(&y, |m| tr(m, j, Some(&g))).is_empty())
        }
        let psi: V = g.mul[31].iter().copied().collect();
        for j in 5..10 {
            assert!(apply(&psi, |m| tr(m, j, Some(&g))).is_empty())
        }
        // Pair vector tags by the symplectic contraction on their symmetric spinor matrices.
        let mut p = V::new();
        let mut metric = Map::new();
        for r in 0..32 {
            for &(x, m) in &g.mul[r] {
                let q = (x & MASK).trailing_zeros() as usize;
                for &(u, a) in &g.mul[31 - r] {
                    if u & MASK == 1 << (31 - q) {
                        *metric.entry((x >> 32, u >> 32)).or_insert(0i64) +=
                            s(r & 21) * s(q & 21) * a * m;
                    }
                }
            }
        }
        // g.mul's component matrices are dual to tag basis. Invert the antidiagonal metric.
        for (&x, &m) in &psi {
            for (&u, &a) in &y {
                if x & u & MASK != 0 {
                    continue;
                }
                if let Some(&n) = metric.get(&(x >> 32, u >> 32)) {
                    assert_ne!(n, 0);
                    inc(
                        &mut p,
                        (x | u) & MASK,
                        (m * a % P) * inv(n) * s(u & ((x & MASK) - 1)),
                    );
                }
            }
        }
        for j in 5..10 {
            assert!(apply(&p, |m| tr(m, j, None)).is_empty())
        }
        println!(
            "opposite product support {} five single flips {:?}",
            p.len(),
            p.get(&([1, 2, 4, 8, 16].iter().fold(0, |x, &r| x | (1usize << r))))
        );
        if p.len() > 0 {
            assert_eq!(p.len(), 11);
            cnt += 1
        }
    }
    assert_ne!(cnt, 0);
    println!(
        "PRV theta4 vector positions {} work {n}, recorded highest and deletion controls passed",
        poses.len()
    );
}
