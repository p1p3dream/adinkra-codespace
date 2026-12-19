include!("h_factors.rs");
fn main() {
    let out = data();
    let mut bins = M::new();
    for (w, (t, s, g, a, b)) in &out {
        let dt = g.len() - 1;
        let ds = tr(g).len() - 1;
        *bins.entry((dt, ds)).or_insert(0) += 1;
        println!("pos {w:?} residue {dt} {ds} inf {a} {b} t {t:?} s {s:?}");
    }
    println!("bins {bins:?}");
    for j in 0..2 {
        let f = out
            .iter()
            .map(|(&w, x)| (w, if j == 0 { &x.0 } else { &x.1 }))
            .collect::<M<_, _>>();
        let factors = split(f.values().copied().filter(|v| v.len() > 1));
        for p in factors {
            let n = f.values().filter(|x| ord(x, &p) > 0).count();
            if n >= 2 {
                println!("axis {j} count {n} {p:?}");
            }
        }
    }
}
