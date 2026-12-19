include!("c1_layer.rs");
type Grid = Vec<Poly>;
fn tr(a: &Grid) -> Grid {
    let m = a.iter().map(Vec::len).max().unwrap();
    (0..m)
        .map(|j| a.iter().map(|v| v.get(j).copied().unwrap_or(0)).collect())
        .collect()
}
fn extract(v: &mut Grid) -> Poly {
    for x in v.iter_mut() {
        trim(x);
    }
    let p = v
        .iter()
        .filter(|x| !x.is_empty())
        .cloned()
        .reduce(gcd)
        .unwrap();
    for x in v.iter_mut() {
        let (q, r) = div(x.clone(), &p);
        assert!(r.is_empty());
        *x = q;
    }
    p
}
fn data() -> M<W, (Poly, Poly, Grid, usize, usize)> {
    let mut out = M::new();
    for l in include_str!("h_det.log")
        .lines()
        .filter(|l| l.starts_with("table "))
    {
        let v = nums(l);
        let a = v[5] as usize;
        let b = v[6] as usize;
        let mut g = v[7..]
            .chunks_exact(b + 1)
            .map(|c| c.to_vec())
            .collect::<Grid>();
        assert_eq!(g.len(), a + 1);
        let s = extract(&mut g);
        let mut h = tr(&g);
        let t = extract(&mut h);
        g = tr(&h);
        let dt = a + 2 - t.len() - g.len();
        let ds = b + 2 - s.len() - h.len();
        out.insert(w(&v), (t, s, g, dt, ds));
    }
    assert_eq!(out.len(), 166);
    out
}
