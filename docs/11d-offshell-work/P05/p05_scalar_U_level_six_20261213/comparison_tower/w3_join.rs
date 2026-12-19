include!("c1_layer.rs");
fn table(s: &str) -> Cap {
    s.lines()
        .filter(|l| l.starts_with('['))
        .map(|l| {
            let a = nums(l);
            (w(&a), *a.last().unwrap())
        })
        .collect()
}
fn main() {
    let (_, prices) = prices();
    let base = table(include_str!("pencil_exact.log"));
    let mut j = base.clone();
    let mut high = Cap::new();
    let mut ctl = Cap::new();
    let mut count = 0;
    for l in include_str!("w3_exact.log").lines().collect::<Vec<_>>()[1..].chunks_exact(2) {
        let u = w(&nums(l[0]));
        let q = nums(l[1])[1];
        assert_eq!(q, j[&u] + 1);
        j.insert(u, q);
    }
    for l in include_str!("w3_short.log")
        .lines()
        .filter(|l| l.starts_with('['))
    {
        let a = nums(l);
        ctl.insert(w(&a), a[7]);
    }
    assert_eq!(ctl, j);
    for l in include_str!("w3_high.log").lines().skip(1) {
        let a = nums(l);
        let u = w(&a);
        assert_eq!(a[5], a[6] + a[7]);
        if a[7] > 0 {
            high.insert(u, a[7]);
        }
        count += a[5];
    }
    assert_eq!(count, 31699);
    let mut sizes = [0, 0];
    let mut n = 0;
    for l in include_str!("w3_cartan.log")
        .lines()
        .filter(|l| l.starts_with('['))
    {
        let a = nums(l);
        let u = w(&a);
        assert_eq!(high[&u], a[7]);
        assert_eq!(j.get(&u).copied().unwrap_or(0), a[8]);
        n += 1;
        sizes[0] += a[9] * a[7];
        sizes[1] += a[9] * a[8];
    }
    assert_eq!(n, high.len());
    println!("exact dimensions {sizes:?}");
    let valid = prices
        .values()
        .flat_map(|r| r.keys().copied())
        .collect::<S<_>>();
    for mut x in [base, j, high] {
        x.insert([0; 5], 2);
        for (&mut_w, &m) in &x {
            let mut u = mut_w;
            u[4] = -u[4];
            assert_eq!(x[&u], m);
            u[4] = u[4].abs();
            assert!(valid.contains(&u), "{u:?}");
        }
        let mut neg = vec![];
        for (h, v) in &prices {
            let price = v
                .iter()
                .map(|(u, n)| x.get(u).copied().unwrap_or(0) * n)
                .sum::<i64>();
            if price < 0 || h == &[0; 5] {
                neg.push((*h, price));
            }
        }
        println!("types {} prices {neg:?}", x.len());
    }
}
