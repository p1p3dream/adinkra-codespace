include!("gd_linear.rs");
fn main() {
    let mut q = std::collections::VecDeque::from([(V::from([(key([31; 3]), 1)]), vec![])]);
    let mut base = Frame::default();
    let mut a = vec![];
    let mut w = Map::<W, Vec<usize>>::new();
    while let Some((v, p)) = q.pop_front() {
        let i = a.len();
        if !base.push(v.clone(), i) {
            continue;
        }
        let t = *v.first_key_value().unwrap().0;
        let weight = add(add(wt(t / 1024), wt(t / 32 % 32)), wt(t % 32)).map(|x| -x);
        w.entry(weight).or_default().push(i);
        for j in 0..5 {
            let mut g = p.clone();
            g.push(j);
            q.push_back((apply(&v, |m| dual(m, j)), g))
        }
        a.push((v, p));
    }
    assert_eq!(a.len(), 4224);
    let mut cols = vec![];
    for i in 0..32 {
        for j in 0..i {
            let u = add(wt(i), wt(j));
            let b = add(HIGH[1], u).map(|z| -z);
            if let Some(v) = w.get(&b) {
                for &l in v {
                    cols.push((l << 32) | (1 << i) | (1 << j));
                }
            }
        }
    }
    let mut memo = Map::new();
    for &x in &cols {
        let l = x >> 32;
        for r in 5..10 {
            memo.entry((l, r))
                .or_insert_with(|| base.coords(apply(&a[l].0, |v| dual(v, r))));
        }
    }
    let op = |x: usize, j: usize| {
        let mut t = tr(x, j + 5, None);
        for (&l, &n) in &memo[&(x >> 32, j + 5)] {
            inc(&mut t, (l << 32) | (x & MASK), n)
        }
        t
    };
    println!(
        "weight positions {} max path {}",
        cols.len(),
        cols.iter().map(|x| a[x >> 32].1.len()).max().unwrap()
    );
    let (b, cost) = sparse(&cols, op);
    println!("work {cost} Hom {}", b.len());
    let mut ser = String::new();
    use std::fmt::Write;
    for (i, z) in b.iter().enumerate() {
        for j in 0..5 {
            assert!(apply(z, |x| op(x, j)).is_empty());
        }
        let mut hist = Map::new();
        for (&x, &n) in z {
            let p = &a[x >> 32].1;
            *hist.entry(p.len()).or_insert(0) += 1;
            write!(ser, "{i} {} {n}", x & MASK).unwrap();
            for &r in p {
                write!(ser, " {r}").unwrap()
            }
            writeln!(ser).unwrap();
        }
        println!("return {i} support {} {:?}", z.len(), hist)
    }
    let name = std::env::args().nth(1).unwrap();
    assert!(!std::path::Path::new(&name).exists());
    std::fs::write(name, ser).unwrap()
}
