// Doubled orthogonal coordinates. D5 stabilizer, B5 spacetime.
use std::collections::BTreeMap as Map;
type W = [i16; 5];
type C = Map<W, i64>;
const D: W = [8, 6, 4, 2, 0];
const B: W = [9, 7, 5, 3, 1];
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] - b[i])
}
fn bump(c: &mut C, w: W, m: i64) {
    *c.entry(w).or_default() += m;
}
fn dim(a: W, r: W) -> i64 {
    let f = |w: W| {
        let mut d = 1i128;
        for i in 0..5 {
            if r == B {
                d *= i128::from(w[i])
            }
            for j in i + 1..5 {
                d *= i128::from(w[i] * w[i] - w[j] * w[j]);
            }
        }
        d
    };
    let n = f(add(a, r));
    let d = f(r);
    assert_eq!(n % d, 0);
    (n / d).try_into().unwrap()
}
fn eig(w: W) -> i16 {
    (0..5).map(|i| w[i] * (w[i] + 2 * D[i])).sum()
}
fn d_ht(mut c: C) -> C {
    for i in 0..5 {
        for j in i + 1..5 {
            for s in [-2, 2] {
                let mut a = [0; 5];
                a[i] = -2;
                a[j] = s;
                for (w, m) in c.clone() {
                    bump(&mut c, add(w, a), -m);
                }
                c.retain(|_, m| *m != 0);
            }
        }
    }
    c.retain(|w, _| w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= w[4].abs());
    assert!(c.values().all(|&n| n > 0));
    c
}
// Fold by even signed permutations, retaining only B-regular positive chamber.
fn fold(x: W) -> Option<(W, i64)> {
    if x.contains(&0) || x.iter().filter(|&&v| v < 0).count() % 2 != 0 {
        return None;
    }
    let mut y = x.map(i16::abs);
    let mut sign = 1;
    for i in 0..5 {
        for j in i + 1..5 {
            if y[i] == y[j] {
                return None;
            }
            if y[i] < y[j] {
                sign = -sign;
                y.swap(i, j);
            }
        }
    }
    Some((sub(y, B), sign))
}
fn main() {
    let mut degrees: Vec<C> = (0..17).map(|_| C::new()).collect();
    bump(&mut degrees[0], [0; 5], 1);
    for bits in 0u32..32 {
        if bits.count_ones() % 2 == 0 {
            let v = std::array::from_fn(|i| if bits >> i & 1 == 0 { 1 } else { -1 });
            for k in (1..=16).rev() {
                for (w, n) in degrees[k - 1].clone() {
                    bump(&mut degrees[k], add(w, v), n);
                }
            }
        }
    }
    let mut s = C::new();
    let mut types = C::new();
    let mut hits = vec![];
    for (k, c) in degrees.into_iter().enumerate() {
        for (&w, &n) in &c {
            bump(&mut s, w, n);
        }
        let mut sum = 0;
        for (w, n) in d_ht(c.clone()) {
            let a = dim(w, D);
            sum += a * n;
            if eig(w) == 117 {
                hits.push(k);
                assert_eq!((a, n), (560, 1));
                println!("117 exterior {}: {:?}, dim {}", k, w, a);
            }
            bump(&mut types, w, n);
        }
        assert_eq!(sum, c.values().sum::<i64>());
    }
    assert_eq!(hits, [3, 13]);
    assert_eq!(s.values().sum::<i64>(), 65536);
    let mut shifted = C::new();
    for bits in 0u32..32 {
        let a = std::array::from_fn(|i| if bits >> i & 1 == 0 { 1 } else { -1 });
        for (&w, &m) in &s {
            bump(&mut shifted, add(a, w), m * (-1i64).pow(bits.count_ones()));
        }
    }
    shifted.retain(|_, n| *n != 0);
    let mut packages = vec![];
    let mut full = C::new();
    for (&w, &n) in &types {
        if w[4] < 0 {
            continue;
        }
        let mut dual = w;
        dual[4] *= -1;
        assert_eq!(types.get(&dual), Some(&n));
        let mut ch = C::new();
        for a in [w, dual].iter().take(if dual == w { 1 } else { 2 }) {
            let start = add(*a, D);
            for (&x, &m) in &shifted {
                if let Some((b, sign)) = fold(add(start, x)) {
                    bump(&mut ch, b, m * sign);
                }
            }
        }
        ch.retain(|_, m| *m != 0);
        let sz = dim(w, D) * if dual == w { 1 } else { 2 };
        assert_eq!(
            ch.iter().map(|(&v, &m)| dim(v, B) * m).sum::<i64>(),
            sz * 65536
        );
        for (&v, &m) in &ch {
            bump(&mut full, v, n * m)
        }
        println!(
            "package {} {:?} c={} size={} available={} negative={}",
            packages.len(),
            w,
            eig(w),
            sz,
            n,
            ch.values().filter(|&&m| m < 0).count()
        );
        if eig(w) == 117 {
            for (a, b) in &ch {
                if a[0] == 11 {
                    println!("117 first-coordinate maximum {:?} {:+}", a, b);
                }
            }
        }
        packages.push((sz, n, ch));
    }
    full.retain(|_, m| *m != 0);
    assert!(full.values().all(|&m| m > 0));
    println!(
        "scalar: {} distinct types, dimension {}",
        full.len(),
        full.iter().map(|(&v, &m)| dim(v, B) * m).sum::<i64>()
    );
    let mut rows: Vec<Vec<i64>> = vec![];
    let mut weights = std::collections::BTreeSet::new();
    for (_, _, ch) in &packages {
        weights.extend(ch.keys().copied());
    }
    for w in weights {
        let row: Vec<i64> = packages
            .iter()
            .map(|(_, _, ch)| *ch.get(&w).unwrap_or(&0))
            .collect();
        if row.iter().any(|&x| x < 0) {
            rows.push(row);
        }
    }
    rows.sort();
    rows.dedup();
    let total: i64 = packages.iter().map(|p| p.1 + 1).product();
    let mut results = vec![];
    for mut i in 0..total {
        let mut size = 0;
        let v: Vec<i64> = packages
            .iter()
            .map(|(s, n, _)| {
                let j = i % (n + 1);
                i /= n + 1;
                size += j * s;
                j
            })
            .collect();
        if rows
            .iter()
            .all(|row| row.iter().zip(&v).map(|(a, b)| a * b).sum::<i64>() >= 0)
        {
            results.push((size, v));
        }
    }
    results.sort();
    println!(
        "{} inequalities; {} inventories; {} lift as characters",
        rows.len(),
        total,
        results.len()
    );
    for r in results.iter().take(12) {
        println!("{:?}", r);
    }

    let marks = [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]];
    let full_bounds = marks.map(|w| full[&w]);
    println!("full scalar marks 65,165,320: {:?}", full_bounds);
    assert_eq!(full_bounds, [1, 18, 2]);
    let mut both = 0;
    let mut with_marks = [0; 2];
    let mut minima = [i64::MAX; 2];
    for (size, v) in &results {
        let lookup = |w: &W| -> i64 {
            packages
                .iter()
                .zip(v)
                .map(|(p, m)| p.2.get(w).copied().unwrap_or(0) * m)
                .sum()
        };
        if rows.iter().all(|row| {
            row.iter()
                .zip(&packages)
                .zip(v)
                .map(|((m, p), x)| m * (p.1 - *x))
                .sum::<i64>()
                >= 0
        }) {
            both += 1;
            assert!(*size == 0 || *size == 65536);
        }
        if marks.iter().all(|w| lookup(w) > 0) {
            for j in 0..=v[3] as usize {
                with_marks[j] += 1;
                if *size < minima[j] {
                    minima[j] = *size;
                    println!(
                        "first marks (require117={j}): {} {:?}, {:?}",
                        size,
                        v,
                        marks.map(|w| lookup(&w))
                    );
                }
            }
        }
    }
    assert_eq!(both, 2);
    println!(
        "two-sided {both}; mark inventories (all,requiring117) {:?}; minima {:?}",
        with_marks, minima
    );
}
