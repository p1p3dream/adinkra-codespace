include!("h_factors.rs");
include!("h_piece.rs");
fn main() {
    let a = data();
    let (_, rows) = prices();
    let mut baseline = Cap::new();
    let mut extra = M::new();
    let mut inf = Cap::new();
    let mut n = 0;
    for (&w, (t, s, g, _, _)) in &a {
        let k = ord(s, &vec![P - 63, 1]);
        baseline.insert(w, k);
        let mut v = g
            .iter()
            .map(|p| {
                p.iter()
                    .rev()
                    .fold(0i64, |x, &v| (x * 63 + v) % P)
                    .rem_euclid(P)
            })
            .collect::<Vec<_>>();
        let mut prod = vec![0; t.len() + v.len() - 1];
        for (i, &x) in t.iter().enumerate() {
            for (j, &y) in v.iter().enumerate() {
                prod[i + j] = (prod[i + j] + x * y) % P;
            }
        }
        let size = prod.len();
        trim(&mut prod);
        assert!(!prod.is_empty());
        inf.insert(w, (size - prod.len()) as i64);
        extra.insert(w, prod);
    }
    let mut pieces = split(extra.values());
    pieces.insert(vec![1]);
    pieces.insert(vec![]);
    let mut open = 0;
    for p in pieces {
        let mut lo = baseline.clone();
        let mut hi = lo.clone();
        for (&w, q) in &extra {
            *hi.get_mut(&w).unwrap() += if p.is_empty() { inf[&w] } else { ord(q, &p) };
        }
        let more = hi
            .iter()
            .filter(|(w, x)| **x > lo[*w])
            .map(|(&w, &x)| (w, x - lo[&w]))
            .collect::<Vec<_>>();
        let dec = constrain(&mut lo, &mut hi, &rows);
        if dec.is_none() {
            open += 1;
        }
        println!("literal {dec:?} more {more:?} piece {p:?}");
        n += 1;
    }
    println!("strata {n} open {open}");
}
