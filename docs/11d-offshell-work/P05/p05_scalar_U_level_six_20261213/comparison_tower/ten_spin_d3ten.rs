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
fn main() {
    let k = 10u32;
    let mut all = M::<W, Vec<(u32, u32)>>::new();
    let mut smaller = M::<W, Vec<u32>>::new();
    for x in 0u32..65536 {
        if ![k - 1, k].contains(&x.count_ones()) {
            continue;
        }
        let w = (0..16)
            .filter(|i| x >> i & 1 == 1)
            .map(wt)
            .fold([0; 4], plus);
        if x.count_ones() == k {
            for i in 0..16 {
                all.entry(plus(w, wt(i))).or_default().push((x, i))
            }
        } else {
            smaller.entry(w).or_default().push(x)
        }
    }
    let mut blades = vec![];
    for i in 0..9 {
        for j in i + 1..9 {
            for h in j + 1..9 {
                let mut row = M::new();
                for l in 0u32..16 {
                    for (a, b, c, t) in [
                        (i, j, h, 1),
                        (j, h, i, 1),
                        (h, i, j, 1),
                        (j, i, h, -1),
                        (i, h, j, -1),
                        (h, j, i, -1),
                    ] {
                        let (x, u) = op(l, a);
                        let (r, d) = op(x, b);
                        let (y, v) = op(r, c);
                        let v = v * d;
                        if u * v == 0 {
                            continue;
                        }
                        *row.entry((y, 15 - l)).or_insert(0) += sg(l & 10) * u * v * t;
                    }
                }
                row.retain(|_, v| *v != 0);
                let (&(a, b), _) = row.first_key_value().unwrap();
                let w = plus(wt(a), wt(b));
                for (&(x, y), &v) in &row {
                    assert_eq!(w, plus(wt(x), wt(y)));
                    assert_eq!(v, -row[&(y, x)]);
                }
                blades.push((w, row))
            }
        }
    }
    let mut sum = 0;
    let mut bad = 0;
    let mut visits = 0u64;
    let mut max = 0;
    for (&w, cols) in &all {
        if w[3] < 0 || !w.windows(2).all(|v| v[0] >= v[1]) {
            continue;
        }
        let n = cols.len();
        max = max.max(n);
        let mut piv = vec![vec![]; n];
        let mut used = 0;
        let mut put = |r: Vec<((u32, u32), i64)>| {
            if used == n {
                return;
            }
            let mut a = vec![0; n];
            for (j, b) in r {
                a[cols.binary_search(&j).unwrap()] += b
            }
            for i in 0..n {
                let t = a[i] % P;
                if t == 0 {
                    continue;
                }
                if piv[i].is_empty() {
                    let u = inv(t);
                    piv[i] = a
                        .iter()
                        .enumerate()
                        .skip(i)
                        .filter(|(_, v)| **v % P != 0)
                        .map(|(j, x)| (j, x * u % P))
                        .collect::<Vec<(usize, i64)>>();
                    used += 1;
                    break;
                }
                for &(j, b) in &piv[i] {
                    a[j] -= b * t;
                    visits += 1;
                }
                assert!(visits < 200000000, "bounded block budget")
            }
        };
        for i in 0..4 {
            let mut z = w;
            z[i] += 2;
            if i < 3 {
                z[i + 1] -= 2
            }
            for &(m, h) in all.get(&z).into_iter().flatten() {
                let mut r = vec![];
                for a in 0..16 {
                    let (x, u) = op(a, 4 + i as u32);
                    let (b, v) = op(x, if i == 3 { 8 } else { i as u32 + 1 });
                    if u * v == 0 {
                        continue;
                    }
                    if h == a {
                        r.push(((m, b), u * v))
                    }
                    if m >> a & 1 != 0 && m >> b & 1 == 0 {
                        let y = m ^ 1 << a;
                        r.push(((y | 1 << b, h), u * v * sgn(m, a) * sgn(y, b)))
                    }
                }
                put(r)
            }
        }
        for &(z, ref blade) in &blades {
            let x = std::array::from_fn(|j| w[j] - z[j]);
            for &m in smaller.get(&x).into_iter().flatten() {
                let mut r = vec![];
                for (&(a, b), &v) in blade {
                    if m >> a & 1 == 0 {
                        r.push(((m | 1 << a, b), sgn(m, a) * v))
                    }
                }
                put(r)
            }
        }
        sum += n;
        if used < n {
            bad += n - used;
            println!("weight {w:?} remaining {}", n - used)
        }
    }
    println!(
        "k {k} blade count {} dominant columns {sum} max {max} visits {visits} remaining {bad}",
        blades.len()
    );
}
