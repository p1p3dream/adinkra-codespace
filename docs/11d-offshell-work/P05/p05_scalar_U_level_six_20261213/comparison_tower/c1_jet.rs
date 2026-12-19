include!("c1_lib.rs");
fn main() {
    let mut exact = M::new();
    for i in 0..4 {
        for l in std::fs::read_to_string(format!("cd-all-{i}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("type "))
        {
            let a = nums(l);
            let w: W = a[..5].try_into().unwrap();
            assert!(exact.insert(w, a[5] as usize).is_none());
        }
    }
    each(|w, n, m, r| {
        let mut cost = 0;
        let hor = echelon(&r[0], &mut cost);
        let cr = hor.range(..n).count();
        assert_eq!(exact.remove(&w), Some(cr));
        let mut cert = single(&r[0], n, Some(0));
        for (_, a) in hor.range(n..) {
            cert.push(a.iter().map(|(&i, &x)| (i - n, x)).collect());
        }
        let piv = echelon(&cert, &mut cost);
        let mut caps = vec![];
        for i in [6, 8, 9] {
            let fixed = if i == 6 {
                r[i].clone()
            } else {
                single(&r[i], n, None)
            };
            let mut b = piv.clone();
            for v in fixed {
                push(&mut b, v, &mut cost);
            }
            caps.push(m - b.len());
        }
        println!(
            "jet {w:?} m {m} C {cr} forced {} caps {caps:?} cost {cost}",
            piv.len()
        );
    });
    assert!(exact.is_empty());
}
