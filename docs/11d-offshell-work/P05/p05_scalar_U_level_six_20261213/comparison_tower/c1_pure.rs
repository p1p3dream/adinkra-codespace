include!("c1_box.rs");
fn main() {
    let (lo, rows) = prices();
    for id in [6, 17, 19] {
        let t = pure(id);
        let mut total = 0;
        for (f, mut hi) in t {
            let mut base = lo.clone();
            assert!(hi.iter().all(|(w, &v)| v >= base[w]));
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
