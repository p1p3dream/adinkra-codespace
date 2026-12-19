include!("c1_lib.rs");
fn pure(rows: &[R], n: usize, flip: bool, cost: &mut usize) -> (usize, Vec<R>) {
    let pair: Vec<R> = rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|(&i, &x)| (if flip { (i + n) % (2 * n) } else { i }, x))
                .collect()
        })
        .collect();
    let b = echelon(&pair, cost);
    (
        b.range(..n).count(),
        b.range(n..)
            .map(|(_, r)| r.iter().map(|(&i, &x)| (i - n, x)).collect())
            .collect(),
    )
}
fn main() {
    let mut cd = M::new();
    let mut v = M::new();
    let mut cap = M::new();
    for i in 0..4 {
        for s in std::fs::read_to_string(format!("cd-all-{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("type "))
        {
            let a = nums(s);
            let w: W = a[..5].try_into().unwrap();
            assert!(cd.insert(w, (a[5] as usize, a[6] as usize)).is_none());
        }
        for s in std::fs::read_to_string(format!("h-v{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("slot "))
        {
            let a = nums(s);
            let w: W = a[..5].try_into().unwrap();
            assert!(v.insert(w, a[6] as usize).is_none());
        }
    }
    for s in include_str!("c1_prices.log")
        .lines()
        .filter(|l| l.starts_with("bound "))
    {
        let a = nums(s);
        let w: W = a[..5].try_into().unwrap();
        cap.insert(w, a[6] as usize);
    }
    each(|w, n, m, r| {
        let mut cost = 0;
        let (cr, d) = pure(&r[0], n, false, &mut cost);
        let (dr, c) = pure(&r[0], n, true, &mut cost);
        let (vr, u) = pure(&r[8], n, true, &mut cost);
        assert_eq!(cd.remove(&w), Some((cr, dr)));
        assert_eq!(v.remove(&w).unwrap_or(cap[&w]), vr);
        let fixed = [c, d, u].concat();
        let piv = echelon(&fixed, &mut cost);
        let mut delta = vec![];
        for j in [0, 8] {
            let mut p = piv.clone();
            for row in single(&r[j], n, Some(841)) {
                push(&mut p, row, &mut cost)
            }
            delta.push(m - p.len());
        }
        println!(
            "core {w:?} m {m} remain {} paired {delta:?} cost {cost}",
            m - piv.len()
        );
    });
    assert!(cd.is_empty() && v.is_empty());
}
