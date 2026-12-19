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
fn dom(w: W) -> bool {
    w[3] >= 0 && w.windows(2).all(|z| z[0] >= z[1])
}
fn main() {
    let j: u32 = std::env::args().nth(1).unwrap().parse().unwrap();
    let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() == j).collect();
    let mut rel = M::<W, Vec<Vec<((u32, u32), i64)>>>::new();
    assert_eq!(j, 3);
    for i in 0..9u32 {
        for a in 0..16 {
            let mut row = vec![];
            let w = plus(axis(i), wt(a));
            for h in 0..9u32 {
                if h == i {
                    continue;
                }
                for l in h + 1..9 {
                    if l == i {
                        continue;
                    }
                    let mut z = M::new();
                    for (u, v, r) in [(h, l, 1), (l, h, -1)] {
                        let mate = |n: u32| if n == 8 { 8 } else { n ^ 4 };
                        let f = |n: u32| if n == 8 { 1 } else { 2 };
                        let (b, d) = op(a, mate(v));
                        let (c, e) = op(b, mate(u));
                        *z.entry(c).or_insert(0) += d * e * r * f(u) * f(v);
                    }
                    for (c, x) in z {
                        if x == 0 {
                            continue;
                        }
                        let form = (1 << i) | (1 << h) | (1 << l);
                        assert_eq!(plus(wt(c), weight(form, axis)), w);
                        row.push(((c, form), sgn(form, i) * x));
                    }
                }
            }
            rel.entry(w).or_default().push(row);
        }
    }
    let mut ops = 0u64;
    for k in [11, 13] {
        let mut all = M::<W, Vec<(u32, u32)>>::new();
        let mut small = M::<W, Vec<u32>>::new();
        for m in 0u32..65536 {
            if m.count_ones() == k - 1 {
                small.entry(weight(m, wt)).or_default().push(m)
            }
            if m.count_ones() != k {
                continue;
            }
            let w = weight(m, wt);
            for &f in &forms {
                let z = plus(w, weight(f, axis));
                if dom(z) {
                    all.entry(z).or_default().push((m, f))
                }
            }
        }
        let mut sum = 0;
        let mut used = 0;
        let mut max = 0;
        let mut report = vec![];
        for (&w, cols) in &all {
            let n = cols.len();
            sum += n;
            max = max.max(n);
            let mut piv = vec![Vec::<(usize, i64)>::new(); n];
            let mut r = 0;
            let mut v = vec![0i64; n];
            'outer: for (&z, rows) in &rel {
                let key = std::array::from_fn(|i| w[i] - z[i]);
                for &m in small.get(&key).into_iter().flatten() {
                    for row in rows {
                        let mut start = n;
                        for &((a, f), x) in row {
                            if m >> a & 1 == 0 {
                                let p = cols.binary_search(&(m | 1 << a, f)).unwrap();
                                start = start.min(p);
                                v[p] += x * sgn(m, a)
                            }
                        }
                        for i in start..n {
                            let y = v[i] % P;
                            if y == 0 {
                                continue;
                            }
                            if piv[i].is_empty() {
                                let t = inv(y);
                                piv[i] = (i..n)
                                    .filter(|&l| v[l] % P != 0)
                                    .map(|l| (l, (v[l] % P) * t % P))
                                    .collect();
                                r += 1;
                                if r == n {
                                    break 'outer;
                                }
                                break;
                            }
                            ops += piv[i].len() as u64;
                            assert!(ops < 200_000_000);
                            for &(l, x) in &piv[i] {
                                v[l] -= y * x
                            }
                        }
                        v[start..].fill(0);
                    }
                }
            }
            used += r;
            if r < n {
                report.push((w, n - r))
            }
        }
        println!("k{k} dominant {used}/{sum} remaining {} largest {max} visits {ops} failures {} first {:?}",sum-used,report.len(),&report[..report.len()]);
        if sum == used {
            break;
        }
    }
}
