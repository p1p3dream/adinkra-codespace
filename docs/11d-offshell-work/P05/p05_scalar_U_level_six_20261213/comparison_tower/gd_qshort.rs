include!("gd_linear.rs");
fn wedge(m: usize, i: usize) -> V {
    if m >> i & 1 == 1 {
        V::new()
    } else {
        V::from([(m | (1 << i), s(m & ((1 << i) - 1)))])
    }
}
fn omega(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (u, c) in wedge(m, 31 - i) {
            ax(&mut v, &wedge(u, i), c * s(i & 21))
        }
    }
    v
}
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
    let mut ar = std::env::args().skip(1);
    let k: i8 = ar.next().unwrap().parse().unwrap();
    let ghost: usize = ar.next().unwrap().parse().unwrap();
    let name = ar.next().unwrap();
    assert!(!std::path::Path::new(&name).exists());
    assert!([2, 4].contains(&k) && (2..=4).contains(&ghost));
    let mut w = [-(ghost as i8); 5];
    let t = 11;
    assert_eq!((k, ghost), (2, 3));
    let h = 0;
    assert_eq!(h, 0);
    w[0] += 2 * k;
    let r = [0, 6, 7, 8, 9];
    let mut left = Map::<(usize, W), Vec<usize>>::new();
    for x in 0..65536usize {
        left.entry((x.count_ones() as usize, ext(x)))
            .or_default()
            .push(x)
    }
    let mut blocks = Map::new();
    for y in 0..65536usize {
        let l = y.count_ones() as usize;
        if l > t {
            continue;
        }
        let a = add(w, ext(y << 16).map(|v| -v));
        if let Some(xs) = left.get(&(t - l, a)) {
            for &x in xs {
                blocks.insert(x | (y << 16), false);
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
            for j in 1 + h..4 {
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
        "theta{t} k{k} ghost{ghost} weight {w:?} raw {} orbits {}",
        blocks.len(),
        cols.len()
    );
    let (b, cost) = sparse(&cols, |i, j| apply(&bank[&i], |m| tr(m, r[j], None)));
    println!("work {cost} nullity {}", b.len());
    assert_eq!(
        b.len(),
        if k == 2 {
            [5, 8, 9][ghost - 2]
        } else {
            [9, 18, 14][ghost - 2]
        }
    );
    let mut joint = Frame::default();
    let mut gg = Frame::default();
    let mut file = std::io::BufWriter::new(std::fs::File::create_new(&name).unwrap());
    use std::io::Write;
    for (i, c) in b.iter().enumerate() {
        let v = apply(c, |x| bank[&x].clone());
        for &j in &r {
            assert!(apply(&v, |m| tr(m, j, None)).is_empty())
        }
        for (&x, &n) in &v {
            write!(&mut file, "{x}:{n} ").unwrap()
        }
        writeln!(&mut file).unwrap();
        let z = apply(&apply(&v, omega), |x| diff(x, 31, None));
        gg.push(
            z.iter()
                .filter(|(m, _)| **m >> 40 != 0)
                .map(|(&x, &n)| (x, n))
                .collect(),
            i,
        );
        joint.push(z, i);
    }
    file.flush().unwrap();
    println!("unused {} next rank {}", gg.0.len(), joint.0.len());
}
