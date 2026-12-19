// Adapted from char117_review.rs: integer verifier. Only inputs: inventory and certificate entries.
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

// E from Gray-code subset sums. X from wedge^3 V10.
fn weights() -> (C, C) {
    let s: Vec<W> = (0..32)
        .map(|n| from_fn(|i| 1 - 2 * ((n >> i) & 1)))
        .collect();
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
    for (i, &a) in v.iter().enumerate() {
        for (j, &b) in v[..i].iter().enumerate() {
            for &c in &v[..j] {
                *x.entry(sum(a, sum(b, c))).or_default() += 1;
            }
        }
    }
    let half: Vec<_> = s
        .into_iter()
        .filter(|a| a.iter().product::<i32>() == 1)
        .collect();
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
    assert_eq!(
        (e.values().sum::<i64>(), x.values().sum::<i64>()),
        (65536, 120)
    );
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
        && y.iter()
            .enumerate()
            .all(|(i, &t)| x[i] >= t && t >= *x.get(i + 1).unwrap_or(&0))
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
                prev.iter()
                    .filter(|(y, _)| between(&x[..n], y))
                    .map(|(_, m)| m)
                    .sum()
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
                let m = d
                    .iter()
                    .filter(|(y, _)| between(&x[..n], &y[..n]))
                    .map(|(_, m)| m)
                    .sum();
                (x[..n].to_vec(), m)
            })
            .collect();
    }
    (tab(ws, |x| prev[x.as_slice()]), d)
}
fn restrict(ws: &[W], f: &C) -> C {
    tab(ws, |y| {
        f.iter()
            .filter(|(x, _)| between(*x, &y))
            .map(|(_, m)| m)
            .sum()
    })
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
    for x in ["00000", "40000", "22200", "11111", "31111"] {
        assert!(!matches!(
            label(x)[1..],
            [4, 0, 0, 0] | [2, 2, 2, 0] | [3, 1, 1, 1]
        ));
    }
    println!("five ordinary tails disjoint from wave tails");
    let ws = grid();
    assert_eq!(ws.len(), 924);
    let (b, d) = dims(&ws);
    let (e, x) = weights();
    let seed = extract(&ws, &x, false);
    assert_eq!(seed, C::from([(label("22200"), 1)]));
    assert_eq!(dot(&seed, &d), 120);
    let raw = tab(&ws, |y| {
        x.iter()
            .map(|(w, m)| m * at(&e, from_fn(|i| y[i] - w[i])))
            .sum()
    });
    let h = extract(&ws, &raw, true);
    let field = extract(&ws, &raw, false);
    assert_eq!(restrict(&ws, &h), field);
    assert!(field.iter().all(|(w, &n)| w[0] <= 11 && n > 0));
    assert_eq!(
        (h.len(), field.len(), dot(&b, &h), dot(&d, &field)),
        (h.len(), field.len(), 7864320, 7864320)
    );
    println!(
        "D5 seed 22200 x1; E=65536 X=120; H={} h={} dimension={}",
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

    // Descending triangular cover, then ascending shadow prices.
    let mut g = C::new();
    let mut q = C::new();
    for &x in ws.iter().rev() {
        let p = at(&h, x) + g.iter().map(|(&y, m)| m * l(x, y)).sum::<i64>();
        if p < 0 {
            g.insert(x, -p);
        }
    }
    for &x in &ws {
        if g.contains_key(&x) {
            let v = d[&x] - q.iter().map(|(&y, m)| m * l(y, x)).sum::<i64>();
            assert!(v > 0);
            q.insert(x, v);
        }
    }
    let p = tab(&ws, |x| {
        at(&h, x) + g.iter().map(|(&y, m)| m * l(x, y)).sum::<i64>()
    });
    assert!(p.values().all(|&v| v > 0));
    assert_eq!(restrict(&ws, &p), tab(&ws, |x| at(&field, x) + at(&g, x)));
    let mut extras = Vec::new();
    for &x in &ws {
        let ask = q.iter().map(|(&y, m)| m * l(y, x)).sum::<i64>();
        assert!(ask <= d[&x]);
        if g.contains_key(&x) {
            assert_eq!(ask, d[&x]);
        } else if ask == d[&x] {
            extras.push(x);
            println!("unused tight gauge column {x:?}");
        }
    }
    assert_eq!((dot(&d, &g), -dot(&h, &q)), (302852, 302852));
    println!("gauge d=302852; LR checked {}. x g q:", ws.len());
    for (x, n) in &g {
        println!("{x:?} {n} {}", q[x]);
    }
    // A = visible complement; K = scalar-invisible. u,v charge D5 rows.
    let (mut a, mut k, mut u, mut v) = (C::new(), C::new(), C::new(), C::new());
    for line in "v 80000 870
v 40000 65
v 84000 27863
u 84222 255255
v 62200 7128
u 62220 7128
v a2200 74382
u 60000 21670
u 66220 57057
v 84400 227392
u 84420 227392
u 42000 65
u 62000 7063
v 84220 255255
v 66200 57057
v 66420 468468
v 66600 125125
u 44442 28314
v 42222 4290
v 44422 4290
v 62222 7128
u 22222 4290
u 84200 255255
v 66422 400257
u 44222 4290
v 44444 28314
v 64442 24024
a 22220 2
a 33111 1
a 33331 1
a 44000 1
a 44222 3
a 44400 2
a 44440 1
a 51111 1
a 53311 2
a 53333 1
a 55311 2
a 55331 1
a 55533 1
a 62200 1
a 62220 2
a 64200 2
a 64222 1
a 64420 1
a 64422 1
a 64442 1
a 66220 2
k 66422 1
a 73111 2
a 73311 1
a 73331 1
a 73333 1
a 75111 1
a 75331 1
a 75511 1
a 84000 1
a 82220 1
a 82222 1
k 80000 1
a 84222 1
a 84420 1
a 91111 1
a 93311 1
k a2200 1
k 44444 1
k 40000 1
k 66600 1
k 84400 1"
        .lines()
    {
        let t: Vec<_> = line.split_whitespace().collect();
        let dest = match t[0] {
            "a" => &mut a,
            "k" => &mut k,
            "u" => &mut u,
            "v" => &mut v,
            _ => panic!(),
        };
        let w = label(t[1]);
        let n = t[2].parse::<i64>().unwrap();
        assert!(ws.contains(&w) && n > 0);
        assert!(dest.insert(w, n).is_none());
    }
    assert!(u.keys().chain(v.keys()).all(|w| field.contains_key(w)));
    let ra = restrict(&ws, &a);
    let rk = restrict(&ws, &k);
    let mut tight = vec![];
    let mut jump = 0;
    for &x in &ws {
        let gap = at(&field, x) - at(&ra, x);
        assert!(0 <= gap && gap <= at(&rk, x));
        jump += (at(&rk, x) - gap) * d[&x];
        let r = restrict(&ws, &C::from([(x, 1)]));
        if r.keys().all(|w| field.contains_key(w)) {
            assert!(dot(&v, &r) <= dot(&u, &r));
        }
        let ask = dot(&v, &r);
        assert!(ask <= b[&x]);
        if ask == b[&x] {
            tight.push(x);
        }
        if [1, 65, 165, 32, 320].contains(&b[&x]) {
            assert_eq!(ask, if x == label("40000") { 65 } else { 0 });
            println!("ordinary type {x:?} cost {ask}");
        }
    }
    assert_eq!(
        (dot(&b, &k), dot(&v, &field) - dot(&u, &field)),
        (1416986, 1416986)
    );
    println!("invisible = 1416986; witness d={jump}; tight columns {tight:?}");
    for (&y, &n) in &g {
        if !tight.iter().any(|x| between(x, &y)) {
            println!("no tight supplier for {y:?} need {n}");
        }
    }

    assert_eq!(extras, vec![label("44440")]);
    let mut delta = C::from([(label("44440"), 1)]);
    for &x in ws.iter().rev() {
        if q.contains_key(&x) {
            let z = delta.iter().map(|(&y, m)| m * l(x, y)).sum::<i64>();
            if z != 0 {
                delta.insert(x, -z);
            }
        }
    }
    assert_eq!(
        delta,
        C::from([
            (label("44440"), 1),
            (label("44200"), -1),
            (label("44220"), -1)
        ])
    );
    assert_eq!((g[&label("44200")], g[&label("44220")]), (2, 3));
    assert!(!tight.iter().any(|x| between(x, &label("44220"))));
    assert_eq!(jump, 478740);
    println!("gauge optimum delta {delta:?}; t<=2; g44220=3-t>=1. K minimum incompatible");
}
