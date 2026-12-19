include!("c1_box.rs");
fn main() {
    let (mut lo, rows) = prices();lo.insert([6,0,0,0,0],1);
    for id in [6, 17, 19] {
        let base = pure(id);
        let fixed = &base[&vec![1]];
        for (f, cap) in &base {
            let mut a = lo.clone();
            let mut b = cap.clone();
            if constrain(&mut a, &mut b, &rows).is_some() {
                continue;
            }
            let plus = b
                .iter()
                .filter(|(k, v)| **v > fixed[*k])
                .map(|(k, v)| (*k, (a[k], *v)))
                .collect::<M<_, _>>();
            let short = lo
                .iter()
                .filter(|(k, v)| **v < fixed[*k])
                .map(|(k, _)| (*k, (a[k], b[k])))
                .collect::<M<_, _>>();
            println!(
                "{id} {} {} plus {plus:?} open {short:?}",
                f.len(),
                f.first().unwrap_or(&-1)
            );
        }
    }
}
