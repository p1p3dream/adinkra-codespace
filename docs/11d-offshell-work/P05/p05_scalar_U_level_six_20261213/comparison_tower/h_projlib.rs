fn shift(a: &Poly) -> Poly {
    let mut c = vec![0; a.len()];
    for &x in a.iter().rev() {
        for i in (1..a.len()).rev() {
            c[i] = (c[i - 1] + 9973 * c[i]) % P;
        }
        c[0] = (x + 9973 * c[0]) % P;
    }
    c
}
fn unit(a: Poly) -> Poly {
    gcd(a, vec![])
}
fn sq(a: &Poly) -> Poly {
    let der = (1..a.len()).map(|i| i as i64 * a[i] % P).collect();
    let q = gcd(a.clone(), der);
    unit(div(a.clone(), &q).0)
}
fn projectors() -> M<(usize, usize), Poly> {
    let mut r = M::new();
    for i in 0..4 {
        for l in std::fs::read_to_string(format!("h-res{i}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("res "))
        {
            let a = nums(l);
            let x = a[0] as usize;
            let y = a[1] as usize;
            assert!(a.len() > 3 && a.len() <= a[2] as usize + 4);
            let q = unit(a[3..].to_vec());
            assert!(r.insert((x, y), q.clone()).is_none());
            assert!(r.insert((y, x), q).is_none());
        }
    }
    assert_eq!(r.len(), 18614);
    r
}
fn common(f: &Poly, g: &Poly) -> Poly {
    if f.len() <= 1 || g.len() <= 1 {
        return vec![1];
    }
    if g.len() > f.len() {
        gcd(g.clone(), f.clone())
    } else {
        gcd(f.clone(), g.clone())
    }
}
