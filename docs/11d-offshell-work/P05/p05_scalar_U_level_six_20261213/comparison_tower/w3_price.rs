include!("c1_layer.rs");
fn main() {
    let (_, r) = prices();
    let mut c = Cap::from([([0; 5], 2)]);
    for l in include_str!("pencil.log")
        .lines()
        .filter(|l| l.starts_with('['))
    {
        let a = nums(l);
        if a[4] >= 0 {
            c.insert(w(&a), a[7]);
        }
    }
    let mut diff = Cap::new();
    for l in include_str!("w3_cartan.log")
        .lines()
        .filter(|l| l.starts_with('['))
    {
        let a = nums(l);
        let k = w(&a);
        let n = c
            .get(&[k[0], k[1], k[2], k[3], k[4].abs()])
            .copied()
            .unwrap_or(0);
        assert!(n <= a[9]);
        if n < a[9] {
            diff.insert(k, a[9] - n);
        }
    }
    println!("differences {diff:?}");
    for x in 0..=1 {
        for y in 0..=1 {
            let mut p = c.clone();
            *p.entry([2, 2, 2, 0, 0]).or_default() += x;
            *p.entry([3, 1, 1, 1, 1]).or_default() += y;
            let mut z = vec![];
            for (h, row) in &r {
                let a = p
                    .iter()
                    .map(|(w, m)| row.get(w).unwrap_or(&0) * m)
                    .sum::<i64>();
                if a < 0 || h == &[0; 5] {
                    z.push((*h, a));
                }
            }
            println!("case {x} {y} {} {z:?}", z.len());
        }
    }
}
