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
fn inventory(
    i: usize,
    v: &mut Vec<i64>,
    sizes: &[(i64, i64)],
    rows: &[Vec<i64>],
    t: &mut [i64; 5],
    min: &mut (i64, Vec<i64>),
) {
    if i < sizes.len() {
        for j in 0..=sizes[i].1 {
            v.push(j);
            inventory(i + 1, v, sizes, rows, t, min);
            v.pop();
        }
        return;
    }
    t[0] += 1;
    let mut ok = true;
    let mut back = true;
    for row in rows {
        let mut x = 0;
        let mut y = 0;
        for j in 0..i {
            x += row[j] * v[j];
            y += row[j] * (sizes[j].1 - v[j]);
        }
        ok &= x >= 0;
        back &= y >= 0;
        if !ok && !back {
            return;
        }
    }
    if ok {
        let size: i64 = sizes.iter().enumerate().map(|(j, (s, _))| s * v[j]).sum();
        t[1] += 1;
        t[2] += v[3];
        if size > 0 && size < min.0 {
            *min = (size, v.clone())
        }
        if back {
            t[3] += 1;
            assert!(size == 0 || size == 65536);
        }
        if size > 0 && size < 65536 {
            t[4] += 1;
        }
    }
}
fn main() {
    let r = [8, 6, 4, 2, 0];
    let mut f = C::new();
    let modes: Vec<W> = (0u32..32)
        .filter(|j| j.count_ones() % 2 == 1)
        .map(|j| std::array::from_fn(|k| 2 * ((j >> k & 1) as i32) - 1))
        .collect();
    for mask in 0..65536 {
        let mut x = [0; 5];
        for j in 0..16 {
            if mask >> j & 1 == 1 {
                x = plus(x, modes[j]);
            }
        }
        put(&mut f, x, 1);
    }
    // Dominant D5 weights: sum alternating permutations of rho, including all 16 sign choices.
    let mut types = C::new();
    for (&w, _) in &f {
        if !(w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= w[4].abs()) {
            continue;
        }
        let x = plus(w, r);
        let mut n = 0;
        for mut p in 0..120 {
            let mut a = r;
            let mut sign = 1;
            for i in 0..5 {
                let j = i + p % (5 - i);
                p /= 5 - i;
                a.swap(i, j);
                if i != j {
                    sign = -sign;
                }
            }
            for t in 0..16 {
                let mut z = t;
                let y = std::array::from_fn(|i| {
                    let s = if a[i] == 0 {
                        0
                    } else {
                        let s = 2 * (z % 2) - 1;
                        z /= 2;
                        s
                    };
                    x[i] - s * a[i]
                });
                n += sign * f.get(&y).unwrap_or(&0);
            }
        }
        assert!(n >= 0);
        if n > 0 {
            types.insert(w, n);
        }
    }
    let mut sizes = vec![];
    let mut cols = vec![];
    let mut full = C::new();
    for (&w, &n) in &types {
        if w[4] < 0 {
            continue;
        }
        let mut c = C::new();
        let mut mass = 0;
        for last in if w[4] == 0 {
            vec![0]
        } else {
            vec![-w[4], w[4]]
        } {
            let mut a = w;
            a[4] = last;
            assert_eq!(types[&a], n);
            mass += dim(a);
            let base = plus(a, r);
            for (&v, &m) in &f {
                let mut b = plus(base, v);
                let neg = b.iter().filter(|&&x| x < 0).count() % 2;
                b = b.map(i32::abs);
                let mut s = 1;
                for j in 1..5 {
                    let mut k = j;
                    while k > 0 && b[k] > b[k - 1] {
                        b.swap(k, k - 1);
                        s = -s;
                        k -= 1;
                    }
                }
                if b.windows(2).any(|w| w[0] == w[1]) {
                    continue;
                }
                if neg == 1 {
                    b[4] = -b[4];
                }
                put(&mut c, std::array::from_fn(|i| b[i] - r[i]), s * m);
            }
        }
        assert_eq!(
            c.iter().map(|(&x, &m)| dim(x) * m).sum::<i64>(),
            mass * 65536
        );
        let l = lift(c);
        if w == [3, 3, 1, 1, 1] {
            assert_eq!(sizes.len(), 3);
            assert_eq!(l[&[11, 1, 1, 1, 1]], -1);
            assert_eq!(l[&[11, 3, 1, 1, 1]], 1);
        }
        for (&x, &m) in &l {
            put(&mut full, x, m * n);
        }
        sizes.push((mass, n));
        cols.push(l);
    }
    assert!(full.values().all(|n| *n >= 0));
    let mut rows = vec![];
    for w in full.keys() {
        let v: Vec<_> = cols.iter().map(|c| *c.get(w).unwrap_or(&0)).collect();
        if v.iter().any(|x| *x < 0) {
            rows.push(v);
        }
    }
    let mut stats = [0; 5];
    let mut min = (i64::MAX, vec![]);
    inventory(0, &mut vec![], &sizes, &rows, &mut stats, &mut min);
    println!(
        "packages {:?}; full types {}",
        sizes,
        full.values().filter(|&&m| m > 0).count()
    );
    println!(
        "tested, lifts, with117 lifts, both, proper nonzero lifts: {:?}",
        stats
    );
    println!("smallest nonempty {:?}; dimension {}", min, min.0 * 65536);
    assert_eq!(stats, [165888, 659, 285, 2, 657]);
    assert_eq!(min.0, 21030);
    // Recognize a valid interlacing family, then remove one endpoint.
    let mut t = C::new();
    let high = [11, 3, 1, 1, 1];
    lower(0, &mut [0; 5], high, &mut t, -1);
    assert_eq!(lift(t.clone()), C::from([(high, 1)]));
    for v in [-1, 1] {
        t.remove(&[11, 1, 1, 1, v]);
    }
    assert_eq!(lift(t)[&[11, 1, 1, 1, 1]], -1);
    println!("missing spinor-pair mutation detected");
}
