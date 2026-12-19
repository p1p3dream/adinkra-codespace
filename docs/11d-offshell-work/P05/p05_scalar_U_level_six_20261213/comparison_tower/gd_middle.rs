include!("gd_linear.rs");
fn swap(x: usize, i: usize) -> (usize, i64) {
    let mut p = x;
    let mut m = 0;
    let mut a = 1;
    while p != 0 {
        let t = p.trailing_zeros() as usize;
        p &= p - 1;
        let u = match t >> i & 3 {
            1 => {
                a *= -1;
                t ^ (3 << i)
            }
            2 => t ^ (3 << i),
            _ => t,
        };
        a *= s(m >> u);
        m |= 1 << u;
    }
    (m, a)
}
fn main() {
    let out = std::env::args().nth(1).unwrap();
    let mut left = Map::<(usize, W), Vec<usize>>::new();
    for i in 0..65536usize {
        left.entry((i.count_ones() as usize, ext(i)))
            .or_default()
            .push(i)
    }
    let mut blocks = Map::new();
    for y in 0..65536usize {
        if y.count_ones() > 13 {
            continue;
        }
        let w = add(ext(y << 16), HIGH[1]).map(|a| -a);
        if let Some(z) = left.get(&(13 - y.count_ones() as usize, w)) {
            for &u in z {
                let x = u | (y << 16);
                blocks.insert(x, false);
            }
        }
    }
    let mut cols = vec![];
    let mut bank = Map::<usize, V>::new();
    for x in blocks.keys().copied().collect::<Vec<_>>() {
        if blocks[&x] {
            continue;
        }
        let mut f = V::from([(x, 1)]);
        let mut ok = true;
        let mut q = vec![x];
        while let Some(y) = q.pop() {
            *blocks.get_mut(&y).unwrap() = true;
            for j in [0, 2, 3] {
                let (z, n) = swap(y, j);
                let v = f[&y] * n;
                if let Some(&c) = f.get(&z) {
                    if c != v {
                        ok = false
                    }
                } else {
                    f.insert(z, v);
                    q.push(z)
                }
            }
        }
        if ok {
            cols.push(x);
            bank.insert(x, f);
        }
    }
    println!(
        "first 33111 primitive at 13 raw {} orbits {}",
        blocks.len(),
        cols.len()
    );
    let (b, cost) = sparse(&cols, |i, j| apply(&bank[&i], |m| tr(m, j + 5, None)));
    assert_eq!(b.len(), 2);
    println!("work {cost} mult {}", b.len());
    let mut basis = Frame::default();
    let mut vs = vec![];
    let mut ser = String::new();
    use std::fmt::Write;
    for b in &b {
        let a = apply(b, |i| bank[&i].clone());
        for j in 5..10 {
            assert!(apply(&a, |x| tr(x, j, None)).is_empty())
        }
        for (i, v) in &a {
            write!(ser, "{i}:{v} ").unwrap()
        }
        ser.push('\n');
        vs.push(a);
    }
    std::fs::write(out, ser).unwrap();
    let f = cover();
    for (j, a) in vs.into_iter().enumerate() {
        let z = emit(&f, 1, &a, None, None);
        println!("column {j} support {}", z.len());
        basis.push(z, j);
    }
    println!("I3 at d13 rank {}", basis.0.len());
}
