include!("h_factors.rs");
fn tor(w: &W) -> bool {
    [[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(w)
}
fn prune(x: &mut S<W>, rows: &M<W, Cap>) {
    loop {
        let n = x.len();
        for (w, r) in rows {
            if tor(w) || r.iter().any(|(j, a)| *a > 0 && x.contains(j)) {
                continue;
            }
            for (k, a) in r {
                if *a < 0 {
                    x.remove(k);
                }
            }
        }
        if n == x.len() {
            return;
        }
    }
}
fn supports() -> M<S<W>, (Poly, Poly)> {
    let a = data();
    let cols = |i: usize| {
        let mut cases = vec![(S::new(), vec![1])];
        let mut inf = S::new();
        let q = a
            .iter()
            .map(|(&w, (t, s, _, dt, ds))| {
                if (if i == 0 { *dt } else { *ds }) > 0 {
                    inf.insert(w);
                }
                (w, if i == 0 { t } else { s })
            })
            .collect::<M<_, _>>();
        cases.push((inf, vec![]));
        for p in split(q.values().copied()) {
            cases.push((
                q.iter()
                    .filter(|(_, f)| ord(f, &p) > 0)
                    .map(|(&w, _)| w)
                    .collect(),
                p,
            ));
        }
        cases
    };
    let mixed = a
        .iter()
        .filter(|(_, (_, _, g, _, _))| g.len() > 1)
        .map(|(&w, _)| w)
        .collect::<S<_>>();
    let mut out = M::new();
    let ca = cols(0);
    let cb = cols(1);
    for (x, t) in &ca {
        for (y, s) in &cb {
            let u = mixed.iter().chain(x).chain(y).copied().collect::<S<_>>();
            out.insert(u, (t.clone(), s.clone()));
        }
    }
    out
}
