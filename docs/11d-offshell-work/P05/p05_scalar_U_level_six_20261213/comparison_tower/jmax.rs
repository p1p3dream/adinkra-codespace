include!("gd_linear.rs");
fn det(mut b: Vec<Vec<i64>>) -> i64 {
    let n = b.len();
    let mut d = 1;
    for i in 0..n {
        let Some(k) = (i..n).find(|&k| b[k][i] != 0) else {
            return 0;
        };
        if k != i {
            b.swap(k, i);
            d = -d
        }
        let f = inv(b[i][i]);
        d = d * b[i][i] % P;
        for l in i + 1..n {
            let c = b[l][i] * f % P;
            for j in i..n {
                b[l][j] = (b[l][j] - c * b[i][j]) % P;
            }
        }
    }
    d.rem_euclid(P)
}
fn clean(mut a: Vec<i64>) -> Vec<i64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    if let Some(&y) = a.last() {
        let v = inv(y);
        for x in &mut a {
            *x = (*x * v).rem_euclid(P)
        }
    }
    a
}
fn gcd(mut a: Vec<i64>, mut b: Vec<i64>) -> Vec<i64> {
    while !b.is_empty() {
        while !a.is_empty() && a.len() >= b.len() {
            let n = a.len() - b.len();
            let v = *a.last().unwrap();
            for (i, &x) in b.iter().enumerate() {
                a[n + i] = (a[n + i] - v * x) % P;
            }
            a = clean(a);
        }
        std::mem::swap(&mut a, &mut b)
    }
    a
}
fn main() {
    for d in [25, 27] {
        let mut rows = vec![];
        for l in std::fs::read_to_string(format!("jhigh{d}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("row "))
        {
            let z: Vec<i64> = l
                .split_once('[')
                .unwrap()
                .1
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|s| s.parse().unwrap())
                .collect();
            rows.push(z)
        }
        let n = rows[0].len() / 2;
        let k = if d == 25 { 8 } else { 3 };
        let deg = if d == 25 { 6 } else { 2 };
        let mut common = vec![];
        let mut maxdeg = 0;
        let mut ct = 0;
        'outer: for v in 0..1u32 << n {
            if v.count_ones() != k {
                continue;
            }
            let a = |t: i64| {
                rows.iter()
                    .map(|r| {
                        (0..n)
                            .filter(|&i| v >> i & 1 != 0)
                            .map(|i| (r[2 * i] + t * r[2 * i + 1]) % P)
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            };
            let bank = (0..=deg + 1).map(|t| a(t as i64)).collect::<Vec<_>>();
            for u in 0..1u32 << rows.len() {
                if u.count_ones() != k {
                    continue;
                }
                let vals = bank
                    .iter()
                    .map(|a| {
                        det(a
                            .iter()
                            .enumerate()
                            .filter_map(|(j, b)| (u >> j & 1 == 1).then(|| b.clone()))
                            .collect())
                    })
                    .collect::<Vec<_>>();
                let mut p = vec![0; deg + 1];
                let mut m = vec![1i64];
                for (i, &y) in vals.iter().enumerate() {
                    let eval =
                        |q: &[i64]| q.iter().rev().fold(0i64, |s, &x| (s * i as i64 + x) % P);
                    if i > deg {
                        assert_eq!(eval(&p).rem_euclid(P), y);
                        break;
                    }
                    let c = (y - eval(&p)) * inv(eval(&m)) % P;
                    for j in 0..=i {
                        p[j] = (p[j] + c * m[j]) % P;
                    }
                    m.push(0);
                    for j in (0..m.len()).rev() {
                        m[j] = ((if j == 0 { 0 } else { m[j - 1] }) - i as i64 * m[j]) % P;
                    }
                }
                let p = clean(p);
                if p.is_empty() {
                    continue;
                }
                ct += 1;
                let q = gcd(common.clone(), p.clone());
                if p.len() > maxdeg || common != q {
                    println!("d {d} rows {u} cols {v} normalized {p:?} gcd {q:?}")
                }
                maxdeg = maxdeg.max(p.len());
                common = q;
                if common.len() == 1 && maxdeg == deg + 1 {
                    break 'outer;
                }
            }
        }
        println!(
            "final d{d} nonzero {ct} gcd {common:?} maxdeg {}",
            maxdeg - 1
        );
    }
}
