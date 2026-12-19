include!("h_factors.rs");
include!("h_projlib.rs");
include!("h_piece.rs");
fn value(g: &Grid, s: i64) -> Poly {
    g.iter()
        .map(|v| {
            v.iter()
                .rev()
                .fold(0, |z, &x| (z * s + x) % P)
                .rem_euclid(P)
        })
        .collect()
}
fn main() {
    let (_, r) = prices();
    let t = data().keys().copied().collect::<Vec<_>>();
    let a = data();
    let b = a.values().collect::<Vec<_>>();
    let res = projectors();
    let mut cases = 0;
    let mut open = 0;
    let mut special = 0;
    let mut cache = M::new();
    for (i, mut u, p) in pieces(true) {
        if i >= 0 {
            let k = i as usize;
            u.retain(|&j| {
                if j == k {
                    return true;
                }
                let d = ord(&b[j].1, &vec![P - 63, 1]);
                if d == 0 {
                    return true;
                }
                let q = cache.entry((k, j)).or_insert_with(|| {
                    let mut q = res[&(k, j + 166)].clone();
                    let f = shift(&value(&b[k].2, 63));
                    let mut f = f;
                    trim(&mut f);
                    for _ in 0..d {
                        let (a, rem) = div(q, &f);
                        assert!(rem.is_empty());
                        q = a;
                    }
                    q
                });
                common(&p, q).len() > 1
                    || common(&p, &shift(&b[j].0)).len() > 1
                    || (b[j].2.len() > 1 && common(&p, &res[&(k, j)]).len() > 1)
                    || (b[j].4 > 0 && common(&p, &shift(tr(&b[k].2).last().unwrap())).len() > 1)
            });
        }
        cases += 1;
        if let Some(x) = support(&u, &t, &r, i, 81) {
            if x == S::from([1, 7]) {
                assert!(support(&u, &t, &r, i, 1).is_none());
                assert!(i == 1 || i == 7);
                assert_eq!(u, x);
                assert_eq!(p, sq(&res[&(1, 7)]));
                assert_eq!(p, res[&(1, 7)]);
                assert_eq!(common(&p, &shift(&value(&b[1].2, 63))).len(), 1);
                special += 1;
            } else {
                println!("open {i} {x:?} input {u:?} p {p:?}");
                open += 1;
            }
        }
    }
    println!("screen {cases} pair {special} unresolved {open}");
}
