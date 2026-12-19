// Independent integer verifier. Only inputs: inventory and certificate entries.
use std::{array::from_fn, collections::BTreeMap};
type W = [i32; 5];
type C = BTreeMap<W, i64>;
fn at(c: &C, y: W) -> i64 {
    c.get(&y).copied().unwrap_or(0)
}
fn sum(x: W, y: W) -> W {
    from_fn(|i| x[i] + y[i])
}
fn canon(x: W) -> W {
    let mut a = x.map(i32::abs);
    a.sort_unstable_by(|x, y| y.cmp(x));
    a
}
fn label(s: &str) -> W {
    assert_eq!(s.len(), 5);
    from_fn(|i| (s.as_bytes()[i] as char).to_digit(16).unwrap() as i32)
}
fn tab(ws: &[W], f: impl Fn(W) -> i64) -> C {
    ws.iter().map(|&w| (w, f(w))).filter(|p| p.1 != 0).collect()
}
fn dot(a: &C, b: &C) -> i64 {
    a.iter().map(|(&w, n)| n * at(b, w)).sum()
}
fn grid() -> Vec<W> {
    let mut v = vec![];
    for n in 0..7i32.pow(5) {
        let mut w = from_fn(|i| 2 * (n / 7i32.pow(i as u32) % 7));
        if canon(w) == w {
            v.push(w);
            for a in &mut w {
                *a += 1
            }
            v.push(w);
        }
    }
    v
}

// E from Gray-code subset sums. X from full spin times (wedge^2 V10 - V10).
fn weights() -> (C, C) {
    let s: Vec<W> = (0..32).map(|n| from_fn(|i| 1 - 2 * ((n >> i) & 1))).collect();
    let v: Vec<W> = (0..10)
        .map(|n| {
            from_fn(|i| {
                if i == n / 2 {
                    if n % 2 == 0 {
                        2
                    } else {
                        -2
                    }
                } else {
                    0
                }
            })
        })
        .collect();
    let mut x = C::new();
    for &w in &s {
        for (i, &a) in v.iter().enumerate() {
            *x.entry(sum(w, a)).or_default() -= 1;
            for &b in &v[..i] {
                *x.entry(sum(sum(w, a), b)).or_default() += 1;
            }
        }
    }
    let half: Vec<_> = s.into_iter().filter(|a| a.iter().product::<i32>() == 1).collect();
    assert_eq!(half.len(), 16);
    let mut e = C::from([([0; 5], 1)]);
    let mut y = [0; 5];
    for n in 1..65536u32 {
        let j = n.trailing_zeros() as usize;
        let sign = if (n >> (j + 1)) & 1 == 0 { 1 } else { -1 };
        y = sum(y, half[j].map(|a| a * sign));
        *e.entry(y).or_default() += 1;
    }
    for (f, bound) in [(&e, 8), (&x, 3)] {
        for (&u, &m) in f {
            assert!(canon(u)[0] <= bound);
            assert_eq!(m, f[&canon(u)]);
        }
    }
    assert_eq!((e.values().sum::<i64>(), x.values().sum::<i64>()), (65536, 1120));
    (e, x)
}

// Terms rho - w(rho) with determinant sign. In D5 the sign of zero
// uniquely completes an even sign pattern; only permutation parity remains.
fn extract(ws: &[W], weights: &C, b: bool) -> C {
    let rho: W = from_fn(|i| 8 - 2 * i as i32 + b as i32);
    let mut terms = vec![(rho, 1i64)];
    for i in 0..5 {
        let mut next = vec![];
        for (x, m) in terms {
            for j in i..5 {
                let mut y = x;
                y.swap(i, j);
                let p = if i == j { m } else { -m };
                next.push((y, p));
                if y[i] != 0 {
                    y[i] *= -1;
                    next.push((y, if b { -p } else { p }));
                }
            }
        }
        terms = next;
    }
    assert_eq!(terms.len(), if b { 3840 } else { 1920 });
    tab(ws, |x| {
        terms
            .iter()
            .map(|(w, m)| {
                let u = canon(from_fn(|i| x[i] + rho[i] - w[i]));
                m * at(weights, u)
            })
            .sum()
    })
}

// Chain dimensions by interlacing down to Spin(2), grouped on the D side.
// b -> d uses all intervals; d -> b omits the last.
fn between(x: &[i32], y: &[i32]) -> bool {
    (x[0] - y[0]) % 2 == 0
        && y.iter().enumerate().all(|(i, &t)| x[i] >= t && t >= *x.get(i + 1).unwrap_or(&0))
}
fn dims(ws: &[W]) -> (C, C) {
    let mut prev = BTreeMap::<Vec<i32>, i64>::new();
    let mut d = C::new();
    for n in 1..=5 {
        let rows: Vec<_> = ws.iter().copied().filter(|x| x[n - 1] == x[4]).collect();
        d = tab(&rows, |x| {
            let m = if n == 1 {
                1
            } else {
                prev.iter().filter(|(y, _)| between(&x[..n], y)).map(|(_, m)| m).sum()
            };
            if x[4] == 0 {
                m
            } else {
                2 * m
            }
        });
        prev = rows
            .iter()
            .map(|x| {
                let m = d.iter().filter(|(y, _)| between(&x[..n], &y[..n])).map(|(_, m)| m).sum();
                (x[..n].to_vec(), m)
            })
            .collect();
    }
    (tab(ws, |x| prev[x.as_slice()]), d)
}
fn restrict(ws: &[W], f: &C) -> C {
    tab(ws, |y| f.iter().filter(|(x, _)| between(*x, &y)).map(|(_, m)| m).sum())
}
fn l(y: W, x: W) -> i64 {
    (0..5)
        .map(|i| match x[i] - y[i] {
            0 => 1,
            2 => -1,
            _ => 0,
        })
        .product()
}
fn main() {
    let ws = grid();
    assert_eq!(ws.len(), 924);
    let (b, d) = dims(&ws);
    let (e, x) = weights();
    let seed = extract(&ws, &x, false);
    assert_eq!(seed, C::from([(label("33111"), 1)]));
    assert_eq!(dot(&seed, &d), 1120);
    let raw = tab(&ws, |y| x.iter().map(|(w, m)| m * at(&e, from_fn(|i| y[i] - w[i]))).sum());
    let h = extract(&ws, &raw, true);
    let field = extract(&ws, &raw, false);
    assert_eq!(restrict(&ws, &h), field);
    assert!(field.iter().all(|(w, &n)| w[0] <= 11 && n > 0));
    assert_eq!((h.len(), field.len(), dot(&b, &h), dot(&d, &field)), (113, 124, 73400320, 73400320));
    println!(
        "D5 seed 3311(+/-1) x1; E=65536 X=1120; H={} h={} dimension={}",
        field.len(),
        h.len(),
        dot(&b, &h)
    );

    // Test LR on all columns including the boundary. Branch costs are
    // dimensions of sign pairs, not single irreducibles.
    for &u in &ws {
        let r = restrict(&ws, &C::from([(u, 1)]));
        assert_eq!(dot(&r, &d), b[&u]);
        let inv = tab(&ws, |y| r.iter().map(|(&w, m)| m * l(y, w)).sum());
        assert_eq!(inv, C::from([(u, 1)]));
    }
    let mut q = C::new();
    let mut g = C::new();
    for (s, j, m) in [
        ("20000", 10, 1),
        ("31111", 288, 2),
        ("33331", 3168, 1),
        ("40000", 64, 3),
        ("42220", 1782, 1),
        ("44440", 10692, 1),
        ("51111", 1728, 1),
        ("a0000", 1782, 1),
        ("b1111", 41184, 1),
    ] {
        q.insert(label(s), j);
        g.insert(label(s), m);
    }
    let cost = tab(&ws, |x| q.iter().map(|(&y, m)| m * l(y, x)).sum());
    let p = tab(&ws, |x| at(&h, x) + g.iter().map(|(&w, m)| m * l(x, w)).sum::<i64>());
    assert_eq!(restrict(&ws, &p), tab(&ws, |x| at(&field, x) + at(&g, x)));
    for &x in &ws {
        assert!(at(&cost, x) <= d[&x]);
        assert_eq!(at(&cost, x) == d[&x], g.contains_key(&x));
        let v = at(&p, x);
        assert!(v >= 0 && v * at(&q, x) == 0);
    }
    assert_eq!((-dot(&h, &q), dot(&g, &d)), (58672, 58672));
    println!(
        "LR=I on {} columns; gauge tight={} dual={} primal={}",
        ws.len(),
        g.len(),
        -dot(&h, &q),
        dot(&g, &d)
    );

    let top = tab(&ws, |x| if x[0] == 10 { at(&h, x) } else { 0 });
    let scalar = label("a0000");
    let mut forced = top.clone();
    assert_eq!(forced.remove(&scalar), Some(-1));
    assert_eq!(forced.len(), 4);
    assert!(forced.iter().all(|(w, &m)| w[1] >= 4 && m == 1));
    assert_eq!(at(&field, scalar), 0);
    assert_eq!(restrict(&ws, &forced)[&scalar], 1);
    println!("height 10: {top:?}; scalar forced=1 available=0");

    let mut debt = 91410;
    let mut charge = tab(&ws, |w| if field.contains_key(&w) && w[0] == 10 && w[1] >= 4 { 91410 } else { 0 });
    for (s, price, need) in [
        ("40000 42000", 275, 3),
        ("42220 44440", 4290, 1),
        ("44440", 28314, 1),
        ("33331", 4224, 1),
        ("b1111", 457600, 1),
    ] {
        let cut: Vec<_> = s.split_whitespace().map(label).collect();
        let deficit = -cut.iter().map(|&w| at(&h, w)).sum::<i64>();
        assert_eq!(deficit, need);
        debt += price * deficit;
        for &x in field.keys() {
            let z = -cut.iter().map(|&w| l(w, x)).sum::<i64>();
            *charge.entry(x).or_default() += price * z.max(0);
        }
        println!("cut {s} need {deficit} price {price}");
    }
    let mut k = C::new();
    for &u in &ws {
        let ask = dot(&charge, &restrict(&ws, &C::from([(u, 1)])));
        assert!(ask <= b[&u]);
        if ask == b[&u] {
            k.insert(u, 1);
            println!("K tight {u:?} cost {ask}");
        }
    }
    assert_eq!(k.len(), 6);
    let rk = restrict(&ws, &k);
    // Transcribed candidate from ten_117_primal.rs, not assumed feasible.
    let mut r = C::new();
    let candidate = "00000 20000 22220 22222 42000 42222 44000 44442 44444 60000 60000
                     80000 84000 a2000 a4000 33111 33333 51111 53111 71111 91111 93111 b3111";
    for s in candidate.split_whitespace() {
        *r.entry(label(s)).or_default() += 1;
    }
    assert!(r.iter().all(|(&w, &m)| m <= at(&rk, w) && m <= at(&field, w)));
    let a = tab(&ws, |x| at(&h, x) - r.iter().map(|(&w, m)| m * l(x, w)).sum::<i64>());
    assert!(a.values().all(|&m| m > 0));
    assert_eq!(restrict(&ws, &a), tab(&ws, |x| at(&field, x) - at(&r, x)));
    let jump = dot(&k, &b) - dot(&r, &d);
    assert_eq!((debt, dot(&k, &b), jump), (586663, 586663, 97524));
    println!(
        "visibility: {} checked ({} under caps), dual={debt} primal={} d={jump}",
        ws.len(),
        ws.iter().filter(|u| u[0] <= 11).count(),
        dot(&k, &b)
    );
    let target = label("31111");
    let suppliers: Vec<_> = k.keys().copied().filter(|u| between(u, &target)).collect();
    assert_eq!(suppliers, [label("b3111")]);
    let cap = debt / b[&suppliers[0]];
    assert!(cap < g[&target]);
    println!("31111 capacity at K minimum <= {cap}, required at gauge minimum = {}", g[&target]);
}
