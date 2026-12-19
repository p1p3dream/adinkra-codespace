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
type Row = V<u32>;
type Sol = M<u32, Row>;
fn id(x: u32, y: u32, z: u32) -> u32 {
    x.min(y) * 256 + x.max(y) * 16 + z
}
fn triid([x, y, z]: T) -> u32 {
    x * 256 + y * 16 + z
}
fn red(p: &Sol, r: &mut Row, vis: &mut usize) {
    while let Some((&j, &x)) = r.first_key_value() {
        if let Some(s) = p.get(&j) {
            *vis += s.len();
            assert!(*vis <= 200000000);
            ax(r, s, -x)
        } else {
            break;
        }
    }
}
fn insert(p: &mut Sol, mut r: Row, vis: &mut usize) {
    red(p, &mut r, vis);
    if let Some((&j, &x)) = r.first_key_value() {
        if j < 4096 {
            sc(&mut r, inv(x));
            p.insert(j, r);
        }
    }
}
fn inverse(vis: &mut usize) -> Sol {
    let mut p = Sol::new();
    for a in 0..16 {
        let mut r = Row::new();
        for u in 0..16 {
            add(&mut r, id(u, 15 - u, a), sg(u & 10));
        }
        insert(&mut p, r, vis);
        for j in 0..9 {
            let mut r = Row::new();
            for u in 0..16 {
                let (z, d) = op(15 - u, j);
                add(&mut r, id(a, u, z), sg(u & 10) * d);
            }
            insert(&mut p, r, vis);
        }
    }
    for j in 0..9 {
        for a in 0..16 {
            for b in a..16 {
                for c in b..16 {
                    let mut r = Row::new();
                    for (x, y, z) in [(a, b, c), (a, c, b), (b, c, a)] {
                        let (t, d) = op(z, j);
                        add(&mut r, id(x, y, t), d);
                    }
                    add(&mut r, 4096 * (1 + j) + triid([a, b, c]), 1);
                    insert(&mut p, r, vis);
                }
            }
        }
    }
    assert_eq!(p.len(), 2176);
    let mut sol = Sol::new();
    for (i, r) in p.into_iter().rev() {
        let mut rhs = Row::new();
        for (j, x) in r {
            if i == j {
                continue;
            }
            if j >= 4096 {
                add(&mut rhs, j, x)
            } else {
                ax(&mut rhs, &sol[&j], -x)
            }
        }
        sol.insert(i, rhs);
    }
    println!(
        "rank {} inverse entries {} visits {vis}",
        sol.len(),
        sol.values().map(Row::len).sum::<usize>()
    );
    sol
}
type Bank = M<(u32, u32), V<(u32, usize)>>;
fn bank() -> Bank {
    let mut b = Bank::new();
    for l in include_str!("ten_levi_module.bank").lines() {
        let v: Vec<u32> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let t = triid([v[0], v[1], v[2]]);
        add(
            b.entry((v[4], t)).or_default(),
            (v[5], v[3] as usize),
            v[6] as i64,
        );
    }
    for l in include_str!("ten_levi_more.bank").lines() {
        let v: Vec<u32> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        if v[3] == 0 {
            add(
                b.entry((v[4], triid([v[0], v[1], v[2]]))).or_default(),
                (v[5], 2usize),
                v[6] as i64,
            );
        }
    }
    b
}
fn main() {
    let mut vis = 0;
    let s = inverse(&mut vis);
    let b = bank();
    let mut good = [[0; 3]; 3];
    let mut bad = good;
    for (i, (m, j)) in [(6143u32, 145u32), (7935, 131), (8183, 273)]
        .into_iter()
        .enumerate()
    {
        for t in 0..16 {
            if let Some(src) = b.get(&(m, t)) {
                for (&(q, k), &x) in src {
                    let (v, d) = spin(j, q);
                    if v == t {
                        good[i][k] += x * d;
                        bad[i][k] += x * d;
                    }
                }
            }
        }
        for r in 0..16 {
            if m >> r & 1 != 0 {
                continue;
            }
            let h = m | 1 << r;
            for (&key, &coef) in &s[&id(0, 0, r)] {
                for u in 0..16 {
                    if h >> u & 1 == 0 {
                        continue;
                    }
                    if let Some(src) = b.get(&(h ^ (1 << u), key % 4096)) {
                        for (&(q, k), &x) in src {
                            let (v, d) = spin(j, q);
                            let (w, e) = op(v, key / 4096 - 1);
                            if w == u {
                                let n = coef * sgn(m, r) * sgn(h, u) * d * e * x;
                                good[i][k] += n;
                                bad[i][k] -= n;
                            }
                        }
                    }
                }
            }
        }
    }
    for mat in [&mut good, &mut bad] {
        for row in mat {
            for x in row {
                *x = x.rem_euclid(P);
            }
        }
    }
    assert_eq!(good, [[0, 0, 33974], [0, 0, 33974], [0, 0, 32356]]);
    assert_eq!(
        bad,
        [[13105, 39311, 44652], [0, 52416, 14075], [48049, 0, 32195]]
    );
    println!("signed {good:?}; wrong sign {bad:?} rejected");
}
