include!("j21core.rs");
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
type Mat = Vec<V>;
fn comm(a: &Mat, b: &Mat) -> Mat {
    (0..a.len())
        .map(|i| {
            let mut r = apply(&a[i], |x| b[x].clone());
            let z = apply(&b[i], |x| a[x].clone());
            ax(&mut r, &z, -1);
            r
        })
        .collect()
}
fn roots(g: &Vector) -> Vec<(Mat, Mat, i64)> {
    let e: Vec<Mat> = (0..5)
        .map(|j| {
            (0..32)
                .map(|i| letter(i, j).map_or_else(V::new, |y| V::from([(y, 1)])))
                .collect()
        })
        .collect();
    let mut q = std::collections::VecDeque::new();
    let mut seen = Map::new();
    for i in 0..5 {
        q.push_back((e[i].clone(), g.act[i + 5].clone()))
    }
    while let Some((a, b)) = q.pop_front() {
        let Some((i, y)) = a.iter().enumerate().find(|(_, y)| !y.is_empty()) else {
            continue;
        };
        let dy = add(wt(*y.keys().next().unwrap()), wt(i).map(|c| -c));
        if seen.contains_key(&dy) {
            continue;
        }
        let mut norm = 0;
        for (p, v) in a.iter().enumerate() {
            for (&u, &x) in v {
                assert_eq!(wt(u), add(wt(p), dy));
                norm = (norm + (x * x) % P) % P;
            }
        }
        assert_ne!(norm, 0);
        assert!(b.iter().any(|v| !v.is_empty()));
        for j in 0..5 {
            q.push_back((comm(&a, &e[j]), comm(&g.act[j + 5], &b)))
        }
        seen.insert(dy, (a, b, inv(norm)));
    }
    assert_eq!(seen.len(), 25);
    seen.into_values().collect()
}
fn expand(v: &V, a: &Mat, scale: i64, z: &mut V) {
    for (&x, &n) in v {
        let mut u = x;
        while u > 0 {
            let i = u.trailing_zeros() as usize;
            u &= u - 1;
            for (&j, &w) in &a[i] {
                if x >> j & 1 == 0 {
                    let t = x ^ (1 << i);
                    inc(
                        z,
                        t | (1 << j),
                        s(x & ((1 << i) - 1)) * s(t & ((1 << j) - 1)) * (scale * n % P) * w % P,
                    );
                }
            }
        }
    }
}
fn lower(m: usize) -> V {
    let mut z = V::new();
    for i in 0..16 {
        if m >> i & 1 == 1 && m >> (31 - i) & 1 == 1 {
            let r = m ^ (1 << i);
            inc(
                &mut z,
                r ^ (1 << (31 - i)),
                s(i & 21) * s(m & ((1 << i) - 1)) * s(r & ((1 << (31 - i)) - 1)),
            );
        }
    }
    z
}
fn main() {
    let g = vector();
    let mut kept = Frame::default();
    let mut known = vec![];
    for (r, h, v) in bank("j21input.log") {
        if r == 1 && h == 1 {
            let b = apply(&v, lower);
            assert!(kept.push(b.clone(), known.len()));
            known.push(b);
        }
    }
    assert_eq!(known.len(), 3);
    let mut idx: Vec<_> = (0..11).collect();
    idx.sort_by_key(|&i| {
        -g.weight[i]
            .iter()
            .enumerate()
            .map(|(j, &x)| x as i32 * (5 - j as i32))
            .sum::<i32>()
    });
    let first = idx[0];
    assert_eq!(g.weight[first], [2, 0, 0, 0, 0]);
    let mut front = Frame::default();
    for (j, v) in known.iter().enumerate() {
        front.push(
            v.iter()
                .filter(|(&x, _)| x >> 32 == first + 1)
                .map(|(&x, &n)| (x & MASK, n))
                .collect(),
            j,
        );
    }
    assert_eq!(front.0.len(), 1);
    let (_, _, start) = bank("j19low.log")
        .into_iter()
        .find(|(_, _, v)| front.push(v.clone(), 3))
        .unwrap();
    let mut tree = Map::from([(first, start)]);
    let ops = roots(&g);
    let mut cost = 0;
    for &i in &idx[1..] {
        let mut out = V::new();
        for (a, b, k) in &ops {
            for (&j, v) in &tree {
                if let Some(&n) = b[j].get(&i) {
                    cost += v.len();
                    assert!(cost < 15000000);
                    expand(v, a, n * k % P, &mut out);
                }
            }
        }
        let j = (5..10)
            .find(|&j| !g.act[j][idx[tree.len() - 1]].is_empty())
            .unwrap();
        let prev = idx[tree.len() - 1];
        let back = apply(&out, |x| tr(x, j, None));
        let (&x, &n) = back.first_key_value().unwrap();
        let sc = -g.act[j][prev][&i] * tree[&prev][&x] % P * inv(n) % P;
        scale(&mut out, sc);
        assert_ne!(sc, 0);
        tree.insert(i, out);
        println!("tag {i} cost {cost} scale {sc}");
    }
    let mut z = V::new();
    for (i, v) in tree {
        for (m, n) in v {
            inc(&mut z, ((i + 1) << 32) | m, n)
        }
    }
    assert!(kept.push(z.clone(), 3));
    known.push(z);
    for v in &known {
        for j in 5..10 {
            assert!(apply(v, |x| op(x, j, &g)).is_empty());
        }
    }
    for v in known {
        println!("vec 1 1 {v:?}")
    }
}
