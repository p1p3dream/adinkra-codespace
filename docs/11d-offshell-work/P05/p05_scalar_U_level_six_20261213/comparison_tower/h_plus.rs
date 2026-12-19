include!("c1_lib.rs");
fn main() {
    let mut p = M::new();
    for s in include_str!("h_63plan.txt").lines() {
        let a = nums(s);
        let w: W = a[..5].try_into().unwrap();
        p.insert(w, a[7] as usize);
    }
    each(|w, n, m, r| {
        if let Some(k) = p.remove(&w) {
            let mut cost = 0;
            let whole = [
                single(&r[0], n, None),
                single(&r[0], n, Some(0)),
                single(&r[8], n, Some(63)),
            ]
            .concat();
            let piv = echelon(&whole, &mut cost);
            assert_eq!(m - piv.len(), k);
            let mut rem = vec![];
            for extra in [r[6].clone(), single(&r[9], n, None)] {
                let mut b = piv.clone();
                for v in extra {
                    push(&mut b, v, &mut cost);
                }
                rem.push(m - b.len());
            }
            println!("plus {w:?} k {k} remain {rem:?} cost {cost}");
        }
    });
    assert!(p.is_empty());
}
