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
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    for (d, bank, rank) in [
        (23, include_str!("j23read.log"), 14),
        (21, include_str!("j21read.log"), 26),
    ] {
        let rows = bank
            .lines()
            .filter(|s| s.starts_with("row "))
            .map(|s| ints(s.split_once('[').unwrap().1))
            .collect::<Vec<_>>();
        let a = |s: i64, r: &Vec<i64>, j: usize| (r[2 * j] + s * r[2 * j + 1]) % P;
        let mut common = vec![];
        for t in 0..=30 {
            let mut b = Frame::default();
            let mut cols = vec![];
            for j in (0..rows[0].len() / 2).rev() {
                let mut x = V::new();
                for (i, r) in rows.iter().enumerate() {
                    inc(&mut x, i, a(t, r, j));
                }
                if b.push(x, j) {
                    cols.push(j)
                }
            }
            assert!(cols.len() <= rank);
            if cols.len() != rank {
                continue;
            }
            let mut idx = (0..rows.len()).collect::<Vec<_>>();
            let mut seed = 2745u64 + t as u64;
            for i in 1..idx.len() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                idx.swap(i, ((seed >> 32) as usize) % (i + 1));
            }
            let mut rr = vec![];
            let mut b = Frame::default();
            for i in idx {
                let mut x = V::new();
                for &j in &cols {
                    inc(&mut x, j, a(t, &rows[i], j));
                }
                if b.push(x, i) {
                    rr.push(i)
                }
            }
            assert_eq!(rr.len(), rank);
            let mut p = vec![0; rank + 1];
            let mut m = vec![1i64];
            for i in 0..=rank + 1 {
                let y = det(rr
                    .iter()
                    .map(|&r| cols.iter().map(|&j| a(i as i64, &rows[r], j)).collect())
                    .collect());
                let eval = |q: &[i64]| q.iter().rev().fold(0i64, |x, &v| (x * i as i64 + v) % P);
                if i > rank {
                    assert_eq!(eval(&p).rem_euclid(P), y);
                    break;
                }
                let c = (y - eval(&p)) * inv(eval(&m)) % P;
                for j in 0..=i {
                    p[j] = (p[j] + c * m[j]) % P
                }
                m.push(0);
                for j in (0..m.len()).rev() {
                    m[j] = ((if j == 0 { 0 } else { m[j - 1] }) - i as i64 * m[j]) % P;
                }
            }
            let p = clean(p);
            assert!(!p.is_empty());
            let g = gcd(common.clone(), p.clone());
            if g != common {
                println!("d {d} rows {rr:?} cols {cols:?} polynomial {p:?} gcd {g:?}");
            }
            common = g;
            if common.len() == 1 {
                break;
            }
        }
        println!("decision d{d} rank {rank} finite gcd {common:?}");
    }
}
