use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn sg(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sgn(m: u32, i: u32) -> i64 {
    sg(m % (1 << i))
}
fn op(i: u32, h: u32) -> (u32, i64) {
    if h == 8 {
        return (i, sg(i));
    }
    let j = h % 4;
    if (i >> j & 1 == 1) != (h >= 4) {
        return (i, 0);
    }
    (i ^ 1 << j, sgn(i, j))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn axis(i: u32) -> W {
    std::array::from_fn(|j| {
        if j as u32 == i {
            2
        } else if j as u32 + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn weight(m: u32, f: fn(u32) -> W) -> W {
    let mut x = m;
    let mut w = [0; 4];
    while x != 0 {
        let j = x.trailing_zeros();
        x &= x - 1;
        w = plus(w, f(j))
    }
    w
}
type V<K> = M<K, i64>;
type T = [u32; 3];
type Spin = (u32, u32);
type F = V<Spin>;
fn add<K: Ord + Copy>(v: &mut V<K>, i: K, x: i64) {
    let m = (*v.get(&i).unwrap_or(&0) + x).rem_euclid(P);
    if m == 0 {
        v.remove(&i);
    } else {
        v.insert(i, m);
    }
}
fn ax<K: Ord + Copy>(v: &mut V<K>, r: &V<K>, a: i64) {
    for (&i, &x) in r {
        add(v, i, x * a)
    }
}
fn sc<K: Ord + Copy>(v: &mut V<K>, x: i64) {
    for y in v.values_mut() {
        *y = *y * x % P;
    }
}
fn root(a: u32, j: u32, up: bool) -> (u32, i64) {
    let (x, y) = if j == 3 {
        if up {
            (8, 3)
        } else {
            (7, 8)
        }
    } else if up {
        (j + 5, j)
    } else {
        (j + 4, j + 1)
    };
    let (u, d) = op(a, x);
    let (v, e) = op(u, y);
    (v, d * e)
}
fn act(a: &F, j: u32, up: bool) -> F {
    let mut out = F::new();
    for (&(m, f), &x) in a {
        let (t, d) = root(f, j, up);
        add(&mut out, (m, t), x * d);
        for i in 0..16 {
            if m >> i & 1 == 0 {
                continue;
            }
            let (t, d) = root(i, j, up);
            if d != 0 && m >> t & 1 == 0 {
                let r = m ^ (1 << i);
                add(&mut out, (r | (1 << t), f), x * d * sgn(m, i) * sgn(r, t));
            }
        }
    }
    out
}
fn tri(a: &V<T>, j: u32, up: bool) -> V<T> {
    let mut out = V::new();
    for (&s, &x) in a {
        for i in 0..3 {
            let (t, d) = root(s[i], j, up);
            let mut z = s;
            z[i] = t;
            z.sort();
            add(&mut out, z, x * d);
        }
    }
    out
}
fn ht<K: Ord + Copy>(b: Vec<K>, mut get: impl FnMut(K) -> V<(u32, K)>) -> Vec<V<K>> {
    let mut p = M::<_, (V<_>, V<_>)>::new();
    let mut a = vec![];
    for i in b {
        let mut x = get(i);
        let mut y = M::from([(i, 1i64)]);
        loop {
            if let Some((&j, &z)) = x.first_key_value() {
                if let Some((u, v)) = p.get(&j) {
                    ax(&mut x, u, -z);
                    ax(&mut y, v, -z)
                } else {
                    sc(&mut x, inv(z));
                    sc(&mut y, inv(z));
                    p.insert(j, (x, y));
                    break;
                }
            } else {
                a.push(y);
                break;
            }
        }
    }
    a
}
fn highest<K: Ord + Copy>(b: Vec<K>, op: impl Fn(&V<K>, u32, bool) -> V<K>) -> Vec<V<K>> {
    ht(b, |i| {
        let mut x = M::new();
        for j in 0..4 {
            for (k, v) in op(&M::from([(i, 1)]), j, true) {
                x.insert((j, k), v);
            }
        }
        x
    })
}
fn fb(v: W) -> Vec<Spin> {
    let mut a = vec![];
    for m in 0u32..65536 {
        if m.count_ones() != 12 {
            continue;
        }
        let w = weight(m, wt);
        for f in 0..16 {
            if plus(w, wt(f)) == v {
                a.push((m, f))
            }
        }
    }
    a
}
fn spin(j: u32, mut a: u32) -> (u32, i64) {
    let mut d = 1;
    for i in 0..4 {
        let u = j >> i & 1;
        let v = j >> (i + 4) & 1;
        if u + v == 1 {
            let (b, c) = op(a, if u == 1 { i } else { i + 4 });
            d *= c;
            a = b
        }
        if u + v == 2 {
            d *= if a >> i & 1 == 1 { 1 } else { -1 }
        }
    }
    if j >> 8 & 1 == 1 {
        d *= sg(a)
    }
    (a, d)
}
fn image(v: W) -> F {
    let b = highest(fb(v), act);
    let solve = ht((0..b.len() as u32).collect(), |i| {
        let mut r = M::new();
        for j in (0u32..512).filter(|x| matches!(x.count_ones(), 3)) {
            for (&(m, f), &x) in &b[i as usize] {
                let (s, e) = spin(j, f);
                let (t, d) = op(s, 0);
                if d * e != 0 && m >> t & 1 == 0 {
                    add(&mut r, (m | (1 << t), j), x * d * e * sgn(m, t));
                }
            }
        }
        r
    });
    println!("plane {}", solve.len());
    assert_eq!(solve.len(), if v == [3; 4] { 1 } else { 2 });
    let mut z = F::new();
    for (&i, &x) in &solve[solve.len() - 1] {
        ax(&mut z, &b[i as usize], x)
    }
    z
}
fn tab() -> M<T, [F; 2]> {
    let mut todo = std::collections::VecDeque::new();
    let mut quads = vec![];
    for i in 0..16 {
        let mut q = V::new();
        for a in 0..16 {
            let mut t = [i, a, 15 - a];
            t.sort();
            add(&mut q, t, sg(a & 10));
        }
        quads.push(q.clone());
        todo.push_back((q, [F::new(), F::new()]));
    }
    for (h, v) in [[3, 1, 1, 1], [3; 4]].into_iter().enumerate() {
        let mut b = vec![];
        for i in 0..16 {
            for j in i..16 {
                for l in j..16 {
                    if plus(plus(wt(i), wt(j)), wt(l)) == v {
                        b.push([i, j, l]);
                    }
                }
            }
        }
        let s = highest(b, tri);
        assert_eq!(s.len(), 1);
        let mut a = [F::new(), F::new()];
        a[h] = image(v);
        println!("{v:?}: source {} target {}", s[0].len(), a[h].len());
        todo.push_back((s[0].clone(), a));
    }
    let mut piv = M::<T, (V<T>, [F; 2])>::new();
    while let Some((mut x, mut y)) = todo.pop_front() {
        loop {
            if let Some((&j, &z)) = x.first_key_value() {
                if let Some((a, b)) = piv.get(&j) {
                    ax(&mut x, a, -z);
                    for k in 0..2 {
                        ax(&mut y[k], &b[k], -z);
                    }
                } else {
                    sc(&mut x, inv(z));
                    for yy in &mut y {
                        sc(yy, inv(z))
                    }
                    for i in 0..4 {
                        let d = tri(&x, i, false);
                        if !d.is_empty() {
                            todo.push_back((d, [act(&y[0], i, false), act(&y[1], i, false)]));
                        }
                    }
                    piv.insert(j, (x, y));
                    break;
                }
            } else {
                assert!(y.iter().all(F::is_empty));
                break;
            }
        }
    }
    assert_eq!(piv.len(), 816);
    let mut out = M::<T, [F; 2]>::new();
    for (i, (x, mut y)) in piv.into_iter().rev() {
        for (j, t) in x {
            if j != i {
                for k in 0..2 {
                    ax(&mut y[k], &out[&j][k], -t)
                }
            }
        }
        out.insert(i, y);
    }
    for (&t, z) in &out {
        for j in 0..4 {
            for up in [false, true] {
                let a = tri(&M::from([(t, 1)]), j, up);
                for k in 0..2 {
                    let mut y = act(&z[k], j, up);
                    for (&u, &x) in &a {
                        ax(&mut y, &out[&u][k], -x);
                    }
                    assert!(y.is_empty())
                }
            }
        }
    }
    for q in quads {
        for k in 0..2 {
            let mut y = F::new();
            for (&t, &x) in &q {
                ax(&mut y, &out[&t][k], x)
            }
            assert!(y.is_empty());
        }
    }
    println!("816 inputs all roots and traces verified");
    out
}
fn main() {
    let f = tab();
    use std::io::Write;
    let mut c = std::fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open("ten_levi_more.bank")
        .unwrap();
    for ([i, j, l], z) in f {
        for h in 0..2 {
            for (&(m, a), &x) in &z[h] {
                writeln!(c, "{i} {j} {l} {h} {m} {a} {x}").unwrap();
            }
        }
    }
}
