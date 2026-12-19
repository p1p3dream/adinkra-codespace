use super::*;
fn swap_sign(m: u16) -> i64 {
    let mut n = 0;
    let mut seen = 0u16;
    for c in C {
        for b in [c, 15 - c] {
            let s = 1u16 << b;
            if m & s != 0 {
                n += (seen & !(s | (s - 1))).count_ones();
                seen |= s;
            }
        }
    }
    sg2(n)
}
fn sg2(n: u32) -> i64 {
    1 - 2 * ((n % 2) as i64)
}
fn cross(x: usize, w: usize) -> i64 {
    sg2((0..8)
        .filter(|&i| x >> i & 1 == 1)
        .map(|i| (w & ((1 << i) - 1)).count_ones())
        .sum())
}
// Direct coefficient of x,w after expanding in local oscillator pairs,
// times 256. Raw inputs in native increasing wedge order.
fn from_raw(x: usize, w: usize) -> Vec<(u16, i64)> {
    let mut v = vec![(0u16, cross(x, w))];
    for (k, c) in C.iter().copied().enumerate() {
        let a = 1u16 << c;
        let b = 1u16 << (15 - c);
        let local: &[(u16, i64)] = match (x >> k & 1, w >> k & 1) {
            (0, 0) => &[(0, 1), (a | b, -H[c])],
            (1, 1) => &[(0, H[c]), (a | b, 1)],
            (1, 0) => &[(a, 1)],
            _ => &[(b, 2)],
        };
        v = v
            .into_iter()
            .flat_map(|(m, n)| local.iter().map(move |&(l, t)| (m | l, n * t)))
            .collect();
    }
    for (m, n) in &mut v {
        *n *= swap_sign(*m);
    }
    v
}
// For specified output y and exterior word m the spectator is forced.
fn sink(m: u16, y: usize) -> Option<(usize, i64)> {
    let mut w = 0;
    let mut coeff = swap_sign(m);
    for (k, c) in C.iter().copied().enumerate() {
        let i = m >> c & 1;
        let j = m >> (15 - c) & 1;
        let b = y >> k & 1;
        match (i, j, b) {
            (1, 0, 1) => coeff *= 2,
            (0, 1, 0) => w |= 1 << k,
            (1, 1, 1) => w |= 1 << k,
            (1, 1, 0) => coeff *= -H[c],
            (0, 0, 1) => {
                w |= 1 << k;
                coeff *= H[c]
            }
            (0, 0, 0) => {}
            _ => return None,
        }
    }
    Some((w, coeff * cross(y, w)))
}
fn order(cols: &[Vec<i64>], p: i64) -> (Vec<usize>, Vec<usize>) {
    let mut basis = M::<usize, Vec<i64>>::new();
    let mut ids = vec![];
    let mut js = vec![];
    for (id, c) in cols.iter().enumerate().rev() {
        let mut a = c.clone();
        for k in (0..c.len()).rev() {
            if a[k] == 0 {
                continue;
            }
            if let Some(v) = basis.get(&k) {
                let l = a[k];
                for j in 0..=k {
                    a[j] = (a[j] - l * v[j]).rem_euclid(p);
                }
            } else {
                let r = pw(a[k], p);
                for x in &mut a {
                    *x = *x * r % p;
                }
                basis.insert(k, a);
                ids.push(id);
                js.push(k);
                break;
            }
        }
    }
    (ids, js)
}
fn det(mut a: Vec<Vec<i64>>, p: i64) -> i64 {
    let mut d = 1;
    for i in 0..a.len() {
        let Some(k) = (i..a.len()).find(|&j| a[j][i] != 0) else {
            return 0;
        };
        if k != i {
            a.swap(k, i);
            d = -d;
        }
        let b = a[i][i];
        d = d * b % p;
        for j in i + 1..a.len() {
            let q = pw(b, p) * a[j][i] % p;
            for l in i..a.len() {
                a[j][l] = (a[j][l] - q * a[i][l]).rem_euclid(p);
            }
        }
    }
    d.rem_euclid(p)
}
pub fn run(args: &[String]) {
    let banks = banks(&args[1]);
    let ps = [65521, 65537];
    let zs = ps.map(|p| seed(&args[2], p));
    let mut ids = vec![];
    let mut rows = vec![];
    for s in include_str!("../rows.log")
        .lines()
        .filter(|s| s.starts_with("row "))
    {
        let (t, c) = s.split_once('[').unwrap();
        let mut it = t.split_whitespace().skip(1);
        let r: i32 = it.next().unwrap().parse().unwrap();
        let u: usize = it.next().unwrap().parse().unwrap();
        let m: u16 = it.next().unwrap().parse().unwrap();
        assert_eq!(r, 0);
        assert!(u.count_ones() % 2 == 0);
        assert!([1, 3].contains(&(16 - m.count_ones())));
        ids.push((r, u, m));
        rows.push(
            c.trim_end_matches(']')
                .split(", ")
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>(),
        );
    }
    let (ri, ci) = order(&rows, ps[0]);
    assert_eq!(ri.len(), 38);
    println!("reverse pivots rows {ri:?} columns {ci:?}");
    let c = src::columns(true).pop().unwrap().1;
    let mut raw = std::collections::HashMap::new();
    let mut out = std::collections::HashMap::new();
    let mut cost = 0;
    let mut visits = 0;
    let mut matrices = [vec![], vec![]];
    let mut neg = 0;
    for &i in &ri {
        let (r, u, m) = ids[i];
        let mut row = [vec![], vec![]];
        for &j in &ci {
            let mut sum = [0i64; 2];
            let mut flipped = 0;
            for &(k, v) in &c[j] {
                let x = k % 256;
                let y = k / 256 % 256;
                let a = k / 65536;
                let Some((w, f)) = sink(m, y) else {
                    continue;
                };
                for b in 0usize..9 {
                    let l = if a == b && a == 0 {
                        1
                    } else if b == 0 || a == 0 || (a - 1) / 2 != (b - 1) / 2 {
                        continue;
                    } else if b % 2 == 1 || a % 2 == 1 {
                        1
                    } else {
                        -1
                    };
                    let term = out.entry((b, u, x, w)).or_insert_with(|| {
                        let mut t = [0i64; 2];
                        for (mask, z) in from_raw(x, w) {
                            visits += 1;
                            let d = raw.entry((b, u, mask)).or_insert_with(|| {
                                let stencil = banks[b].single(b, (r, u, mask));
                                cost += stencil.len();
                                assert!(cost <= 15000000);
                                std::array::from_fn::<_, 2, _>(|q| {
                                    stencil
                                        .iter()
                                        .map(|(&(s, h, g), n)| {
                                            n * zs[q]
                                                .get(&(s, h))
                                                .and_then(|v| v.get(&g))
                                                .copied()
                                                .unwrap_or(0)
                                        })
                                        .sum::<i64>()
                                        .rem_euclid(ps[q])
                                })
                            });
                            for q in 0..2 {
                                t[q] += z * d[q];
                            }
                        }
                        std::array::from_fn::<_, 2, _>(|q| {
                            t[q].rem_euclid(ps[q]) * pw(256, ps[q]) % ps[q]
                        })
                    });
                    for q in 0..2 {
                        sum[q] += term[q] * v * l * f;
                    }
                    flipped += term[0] * v * f;
                }
            }
            for q in 0..2 {
                row[q].push(sum[q].rem_euclid(ps[q]));
            }
            assert_eq!(row[0].last(), Some(&rows[i][j]));
            if flipped.rem_euclid(ps[0]) != rows[i][j] {
                neg += 1;
            }
        }
        for q in 0..2 {
            matrices[q].push(row[q].clone());
        }
    }
    assert!(neg > 0);
    println!("matched 1444/1444, root-sign mutation changes {neg}; native stencils {} terms {cost}; mask visits {visits}",raw.len());
    for (p, mut a) in ps.into_iter().zip(matrices) {
        let d = det(a.clone(), p);
        assert_ne!(d, 0);
        a[1] = a[0].clone();
        assert_eq!(det(a, p), 0);
        println!("p={p} determinant {d}, duplicate row rejected");
    }
}
