include!("c1_layer.rs");
fn main() {
    let (mut lo, rows) = prices();
    assert_eq!(lo.insert([6, 0, 0, 0, 0], 1), Some(0));
    assert_eq!(lo.insert([5, 3, 1, 1, 1], 1), Some(0));
    for (i, id) in [6, 17, 19].into_iter().enumerate() {
        let mut t = pure(id);
        let mut jet = Cap::new();
        for s in include_str!("c1_jet.log").lines() {
            let v = nums(s);
            assert!(jet.insert(w(&v), v[8 + i]).is_none());
        }
        assert_eq!(jet.len(), 166);
        let z = t.get_mut(&vec![0, 1]).unwrap();
        for (&u, d) in z {
            *d = (*d).min(jet[&u]);
        }
        let mut total = 0;
        for (f, mut hi) in t {
            let mut base = lo.clone();
            assert!(hi.iter().all(|(w, &v)| v >= lo[w]));
            let ans = constrain(&mut base, &mut hi, &rows);
            let span = hi.values().sum::<i64>() - base.values().sum::<i64>();
            if ans.is_none() {
                total += 1;
            }
            println!("id {id} {f:?} {ans:?} slack {span}");
        }
        println!("open {id} {total}");
    }
}
