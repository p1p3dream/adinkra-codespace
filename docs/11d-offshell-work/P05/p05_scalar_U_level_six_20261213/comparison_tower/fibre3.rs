// Independent inverse branching: no B5 Weyl product or short-root fold.
use std::collections::BTreeMap as Map;
type W = [i32; 5];
type C = Map<W, i64>;
fn put(c: &mut C, x: W, v: i64) {
    *c.entry(x).or_default() += v;
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn dim(x: W) -> i64 {
    let d = |x: W| {
        let mut n = 1i128;
        for i in 0..5 {
            for j in 0..i {
                n *= i128::from(x[j] * x[j] - x[i] * x[i]);
            }
        }
        n
    };
    let r = [8, 6, 4, 2, 0];
    let a = d(plus(x, r));
    let b = d(r);
    assert_eq!(a % b, 0);
    (a / b).try_into().unwrap()
}
fn lower(i: usize, y: &mut W, x: W, c: &mut C, m: i64) {
    if i == 5 {
        put(c, *y, -m);
        return;
    }
    let z = if i == 4 { -x[i] } else { x[i + 1] };
    for v in (z..=x[i]).step_by(2) {
        y[i] = v;
        lower(i + 1, y, x, c, m);
    }
}
fn lift(mut c: C) -> C {
    let mut z = C::new();
    while let Some((&w, &n)) = c.last_key_value() {
        if n == 0 {
            c.remove(&w);
            continue;
        }
        assert!(w[4] >= 0);
        put(&mut z, w, n);
        lower(0, &mut [0; 5], w, &mut c, n);
        assert_eq!(c[&w], 0);
    }
    z
}
fn d_highest(a: W) -> Option<(W, i64)> {
    let mut w = a.map(i32::abs);
    let mut sign = 1;
    for i in 1..5 {
        for j in (1..=i).rev() {
            if w[j - 1] == w[j] {
                return None;
            }
            if w[j - 1] > w[j] {
                break;
            }
            w.swap(j, j - 1);
            sign *= -1;
        }
    }
    if a.iter().filter(|&&x| x < 0).count() % 2 == 1 {
        w[4] *= -1;
    }
    Some((plus(w, [-8, -6, -4, -2, 0]), sign))
}
fn product(s: &C, w: W) -> C {
    let mut d = C::new();
    for (&v, &n) in s {
        if let Some((u, k)) = d_highest(plus(plus(w, [8, 6, 4, 2, 0]), v)) {
            put(&mut d, u, n * k)
        }
    }
    assert!(d.values().all(|&x| x >= 0));
    d
}
fn price(w: W) -> i64 {
    dim(w) * if w[4] == 0 { 1 } else { 2 }
}
fn main() {
    let mut s = vec![C::new(); 9];
    let mut f = C::new();
    for v in 0..65536u32 {
        let mut w = [0; 5];
        for i in (0..32u32).filter(|i| i.count_ones() % 2 == 0) {
            if v >> (i / 2) & 1 == 1 {
                w = plus(w, std::array::from_fn(|j| 2 * ((i >> j) & 1) as i32 - 1));
            }
        }
        put(&mut f, w, 1);
        let d = v.count_ones() as usize;
        if let Some((t, z)) = d_highest(plus(w, [8, 6, 4, 2, 0])) {
            put(&mut s[d.min(16 - d)], t, z);
        }
    }
    let mut base = C::new();
    let mut list = vec![];
    for (j, c) in s.iter().enumerate() {
        let mut a = C::new();
        for (&w, &b) in c {
            if b == 0 {
                continue;
            }
            assert!(b > 0);
            for (x, v) in product(&f, w) {
                put(&mut a, x, b * v);
            }
        }
        let size = a.iter().map(|(&x, &v)| v * dim(x)).sum::<i64>();
        for (&x, &v) in &a {
            put(&mut base, x, v);
        }
        a.retain(|_, v| *v != 0);
        println!("class {j} types {} size {size}", a.len());
        list.push(lift(a));
    }
    assert_eq!(base.iter().map(|(&x, &v)| v * dim(x)).sum::<i64>(), 1 << 32);
    let total = lift(base.clone());
    let small = base
        .iter()
        .filter_map(|(&w, &d)| (w[4] >= 0 && d > 0 && price(w) < 29062).then_some(w))
        .collect::<Vec<_>>();
    let mut mat = Map::new();
    for (i, &w) in small.iter().enumerate() {
        let mut y = C::from([(w, 1)]);
        if w[4] > 0 {
            let mut u = w;
            u[4] *= -1;
            y.insert(u, 1);
        }
        for (z, n) in lift(y) {
            mat.entry(z).or_insert(vec![0i128; small.len()])[i] = n as i128;
        }
    }
    println!("{} cheap packages, {} rows", small.len(), mat.len());
    for mask in [1, 2, 509] {
        let mut v = C::new();
        for i in 0..9 {
            if mask >> i & 1 != 0 {
                for (&x, &z) in &list[i] {
                    put(&mut v, x, z)
                }
            }
        }
        let m = small.len();
        let n = mat.len() * 2;
        let mut a = vec![vec![0i128; n + m + 1]; m + 1];
        let mut keys = vec![];
        for (&z, r) in &mat {
            let l = *v.get(&z).unwrap_or(&0);
            let b = *total.get(&z).unwrap_or(&0);
            for (sg, d) in [(1, -l), (-1, l - b)] {
                let j = keys.len();
                keys.push((z, sg, d));
                a[m][j] = -(d as i128);
                for i in 0..m {
                    a[i][j] = sg * r[i];
                }
            }
        }
        let mut basic = Vec::new();
        for i in 0..m {
            basic.push(n + i);
            a[i][n + i] = 1;
            a[i][n + m] = price(small[i]) as i128;
        }
        for step in 0..5000 {
            let Some(j) = (0..n + m).find(|&j| a[m][j] < 0) else {
                break;
            };
            let Some(i) = (0..m).filter(|&i| a[i][j] > 0).min_by(|&i, &k| {
                (a[i][n + m] * a[k][j], basic[i]).cmp(&(a[k][n + m] * a[i][j], basic[k]))
            }) else {
                panic!("unbounded")
            };
            basic[i] = j;
            for h in 0..=m {
                if h == i || a[h][j] == 0 {
                    continue;
                }
                let x = a[h][j];
                let y = a[i][j];
                let d = gcd(x, y);
                for k in 0..=n + m {
                    a[h][k] = a[h][k] * (y / d) - a[i][k] * (x / d);
                }
                let d = a[h].iter().copied().fold(0, gcd);
                for k in 0..=n + m {
                    a[h][k] /= d;
                }
            }
            assert!(step != 4999);
        }
        let den = (0..m).fold(1, |d, i| d / gcd(d, a[i][basic[i]]) * a[i][basic[i]]);
        let mut used = vec![0i128; m];
        let mut cost = 0i128;
        for i in 0..m {
            let j = basic[i];
            if j >= n {
                continue;
            }
            let (z, sg, d) = keys[j];
            let value = a[i][n + m] * (den / a[i][j]);
            assert!(value >= 0);
            if value == 0 {
                continue;
            }
            for k in 0..m {
                used[k] += value * sg * mat[&z][k];
            }
            cost += value * (d as i128);
            println!("cut {z:?} sign {sg} rhs {d} price {value}");
        }
        for k in 0..m {
            assert!(used[k] <= den * price(small[k]) as i128);
        }
        println!("mask {mask} dual {cost}/{den}");
        assert!(cost >= 29062 * den);
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
