include!("j23core.rs");
fn cstar(x: usize, i: usize, g: &Vector) -> V {
    let mut v = V::new();
    if x >> i & 1 == 0 {
        inc(&mut v, x | (1 << i), s(x & ((1 << i) - 1)))
    }
    for &(r, n) in &g.mul[i] {
        let m = r & MASK;
        if x & m == 0 {
            continue;
        }
        let mut t = tags(x >> 32);
        if let Some(j) = t.iter().position(|&y| y + 1 == r >> 32) {
            t.remove(j);
            inc(
                &mut v,
                ((x & MASK) ^ m) | (pack(t) << 32),
                s(x & (m - 1)) * n,
            );
        }
    }
    v
}
fn ostar(x: usize, j: usize, g: &Vector) -> V {
    let mut v = V::new();
    for (m, y) in tr(x & MASK, j + 5, None) {
        inc(&mut v, (x & !MASK) | m, y)
    }
    let mut t = tags(x >> 32);
    for k in 0..t.len() {
        let orig = t[k];
        if k > 0 && orig == t[k - 1] {
            continue;
        }
        for (r, a) in g.act[j].iter().enumerate() {
            if let Some(&n) = a.get(&orig) {
                t[k] = r;
                let count = t.iter().filter(|&&u| u == r).count() as i64;
                inc(&mut v, (x & MASK) | (pack(t.clone()) << 32), n * count % P);
                t[k] = orig;
            }
        }
    }
    v
}
fn bank(path: &str) -> Vec<(usize, usize, V)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|s| s.strip_prefix("vec "))
        .map(|s| {
            let a: Vec<i64> = s
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|x| x.parse().unwrap())
                .collect();
            (
                a[0] as usize,
                a[1] as usize,
                a[2..]
                    .chunks_exact(2)
                    .map(|x| (x[0] as usize, x[1]))
                    .collect(),
            )
        })
        .collect()
}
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
fn lower(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (x, f) in diff(m, i, None) {
            ax(&mut v, &diff(x, 31 - i, None), s(i & 21) * f);
        }
    }
    v
}
fn main() {
    let vv = bank("j21input.log");
    let mut ok = false;
    for (r, h, v) in vv.iter().take(2) {
        assert_eq!((*r, *h), (0, 0));
        let mut z = v.clone();
        scale(&mut z, 32);
        ax(&mut z, &apply(&apply(v, lower), omega), -1);
        let zz = apply(&apply(&z, lower), omega);
        let mut diff0 = z.clone();
        scale(&mut diff0, -5);
        ax(&mut diff0, &zz, 1);
        assert!(diff0.is_empty());
        let r = apply(&apply(&z, |m| diff(m, 31, None)), |m| diff(m, 15, None));
        if let Some((m, c)) = r.first_key_value() {
            ok = true;
            println!("V5 theta21 projector 32-ef hits J0 at {m} value {c}");
        }
    }
    assert!(ok);
    let g = vector();
    let mut tests = 0;
    let mut mutant = 0;
    for x in (0..32usize).map(|i| 0x8944115au32.rotate_left(i as u32) as usize) {
        for j in 0..5 {
            for t in 0..11 {
                let m = x | (pack(vec![t, t, (t + 2) % 11]) << 32);
                for (k, v) in op(m, j, &g) {
                    let a = ostar(k, j, &g);
                    assert_eq!((a[&m] - v) % P, 0);
                    tests += 1;
                    if tags(k >> 32) != tags(m >> 32) && v.abs() == 2 {
                        mutant += 1
                    }
                }
                for (k, v) in ostar(m, j, &g) {
                    assert_eq!((op(k, j, &g)[&m] - v) % P, 0);
                    tests += 1;
                }
            }
        }
        for i in 0..32 {
            let m = x | (pack(vec![i % 11, i % 11]) << 32);
            for (k, v) in c(&V::from([(m, 1)]), i, &g, false) {
                assert_eq!((cstar(k, i, &g)[&m] - v) % P, 0);
                tests += 1;
            }
            for (k, v) in cstar(m, i, &g) {
                assert_eq!((c(&V::from([(k, 1)]), i, &g, false)[&m] - v) % P, 0);
                tests += 1;
            }
        }
    }
    assert!(mutant > 0);
    println!("adjoint coefficients {tests} repeated terms {mutant}");
}
