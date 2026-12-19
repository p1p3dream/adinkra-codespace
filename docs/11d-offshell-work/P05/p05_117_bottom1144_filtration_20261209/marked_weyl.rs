use std::collections::BTreeMap;
type G = BTreeMap<i32, i32>;
fn add(g: &mut G, k: i32, v: i32) {
    *g.entry(k).or_default() += v;
}
fn prod(a: &G, b: &G) -> G {
    let mut g = G::new();
    for (&i, &x) in a {
        for (&j, &y) in b {
            add(&mut g, i + j, x * y)
        }
    }
    g
}
fn ext(v: &[i32], n: usize) -> G {
    fn rec(v: &[i32], n: usize, k: i32, g: &mut G) {
        if n == 0 {
            add(g, k, 1);
            return;
        }
        for (i, &a) in v.iter().enumerate() {
            rec(&v[i + 1..], n - 1, k + a, g);
        }
    }
    let mut g = G::new();
    rec(v, n, 0, &mut g);
    g
}
fn sym2(v: &[i32]) -> G {
    let mut g = G::new();
    for (i, &a) in v.iter().enumerate() {
        for &b in &v[i..] {
            add(&mut g, a + b, 1)
        }
    }
    g
}
fn m(i: usize, j: usize) -> i32 {
    match (i, j) {
        (0, 0) => -4,
        (1, 1) => 4,
        (2, 3) | (3, 2) => 1,
        (i, j) if i == j && i >= 4 => 1,
        _ => 0,
    }
}
fn inv4(i: usize, j: usize) -> i32 {
    match (i, j) {
        (0, 0) => -1,
        (1, 1) => 1,
        (2, 3) | (3, 2) => 4,
        (i, j) if i == j && i >= 4 => 4,
        _ => 0,
    }
}
fn form(a: usize, b: usize) -> i32 {
    (m(1, a) - m(0, a)) * m(2, b) - (m(1, b) - m(0, b)) * m(2, a)
}
fn r(a: usize, b: usize, c: usize, d: usize) -> i32 {
    form(a, b) * form(c, d)
} // 16 V*
fn kul(a: usize, b: usize, c: usize, d: usize) -> i32 {
    let t = |a, b| m(2, a) * m(2, b);
    m(a, c) * t(b, d) + m(b, d) * t(a, c) - m(a, d) * t(b, c) - m(b, c) * t(a, d)
}
fn w2(a: usize, b: usize, c: usize, d: usize) -> i32 {
    2 * r(a, b, c, d) - kul(a, b, c, d)
} // 32 W projection
fn trace(f: fn(usize, usize, usize, usize) -> i32, lo: usize, b: usize, d: usize) -> i32 {
    (lo..11)
        .flat_map(|a| (lo..11).map(move |c| inv4(a, c) * f(a, b, c, d)))
        .sum()
}
fn main() {
    // Ordered source frame: p,n,x,x-dual,z_1..z_7. This is geometry only.
    for (b, d) in (0..11).flat_map(|b| (0..11).map(move |d| (b, d))) {
        assert_eq!(trace(r, 0, b, d), 0);
        if b != 0 && d != 0 {
            assert_eq!(trace(r, 1, b, d), 16 * m(2, b) * m(2, d));
            assert_eq!(trace(w2, 1, b, d), 0);
        }
    }
    for a in 0..11 {
        for b in 0..11 {
            for c in 0..11 {
                for d in 0..11 {
                    let z = r(a, b, c, d);
                    assert_eq!(z, -r(b, a, c, d));
                    assert_eq!(z, r(c, d, a, b));
                    assert_eq!(z + r(a, c, d, b) + r(a, d, b, c), 0);
                    if [a, b, c, d].iter().all(|&i| i > 0) {
                        let z = w2(a, b, c, d);
                        assert_eq!(z + w2(a, c, d, b) + w2(a, d, b, c), 0);
                    }
                }
            }
        }
    }
    // Three independent restriction components (R scaled by 16, Weyl projection by 32).
    assert_eq!(r(0, 3, 0, 3), 16);
    assert_eq!(r(0, 3, 1, 3), 16);
    assert_eq!(w2(3, 4, 3, 4), -1);
    for d in 1..11 {
        let tr = (1..11)
            .flat_map(|a| (1..11).map(move |c| inv4(a, c) * r(0, a, c, d)))
            .sum::<i32>();
        assert_eq!(tr, 0);
    }
    let mut v = vec![-1, 1];
    v.extend([0; 9]);
    let mut f = sym2(
        &ext(&v, 2)
            .into_iter()
            .flat_map(|(k, n)| vec![k; n as usize])
            .collect::<Vec<_>>(),
    );
    for (k, n) in ext(&v, 4).into_iter().chain(sym2(&v)) {
        add(&mut f, k, -n);
    }
    assert_eq!(
        f,
        G::from([(-2, 44), (-1, 240), (0, 576), (1, 240), (2, 44)])
    );
    let vt = G::from([(-1, 1), (0, 9), (1, 1)]);
    assert_eq!(prod(&vt, &G::from([(0, 1)])), vt);
    println!(
        "Weyl input: exact trace and algebraic curvature identities; scaled 54/320/770 controls [16,16,-1]; boost dimensions {f:?}"
    );
    let b = [(-2, 1), (-1, 2), (0, 4), (1, 2), (2, 1)];
    let mut blocks = 0;
    for (mu, n) in b {
        let d: Vec<_> = (0..=20)
            .filter(|x| (x + mu - 3) % 2 == 0 && x + mu - 3 < 0)
            .collect();
        blocks += d.len() * n;
        println!("mu={mu:+}, compact_types={n}, J-positive forbidden d={d:?}");
    }
    assert_eq!(blocks, 12);
    println!(
        "PASS 12 compact-isotypic pole blocks, not 12 scalar rows; no seed, ordinary TT or physical calculation"
    );
}
