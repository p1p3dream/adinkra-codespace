const P: i64 = 2147483647;
fn mul(a: i64, b: i64) -> i64 {
    (a * b).rem_euclid(P)
}
fn inv(a: i64) -> i64 {
    let mut v = 1;
    for j in (0..31).rev() {
        v = mul(v, v);
        if (P - 2) >> j & 1 != 0 {
            v = mul(v, a)
        }
    }
    assert_eq!(mul(v, a), 1);
    v
}
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn read(s: &str) -> Vec<Vec<i64>> {
    s.lines()
        .filter(|s| s.starts_with("row "))
        .map(|s| ints(s.split_once('[').unwrap().1))
        .collect()
}
fn at(a: &[Vec<i64>], rows: &[i64], cols: &[i64], t: i64) -> Vec<Vec<i64>> {
    rows.iter()
        .map(|&i| {
            cols.iter()
                .map(|&j| {
                    let r = &a[i as usize];
                    let k = 2 * j as usize;
                    (r[k] + mul(t, r[k + 1])).rem_euclid(P)
                })
                .collect()
        })
        .collect()
}
fn piv(mut a: Vec<Vec<i64>>) -> (i64, Vec<i64>, Vec<i64>) {
    let n = a.len();
    let m = a[0].len();
    let mut idx = (0..n as i64).collect::<Vec<_>>();
    let mut d = 1;
    let mut r = 0;
    let mut cols = vec![];
    for j in (0..m).rev() {
        let Some(i) = (r..n).rev().find(|&i| a[i][j] != 0) else {
            continue;
        };
        if i != r {
            d = P - d;
            idx.swap(i, r);
            a.swap(i, r)
        }
        d = mul(d, a[r][j]);
        let iv = inv(a[r][j]);
        for k in r + 1..n {
            let c = mul(a[k][j], iv);
            for l in 0..j {
                a[k][l] = (a[k][l] - mul(c, a[r][l])).rem_euclid(P);
            }
        }
        r += 1;
        cols.push(j as i64);
    }
    idx.truncate(r);
    if r * (r - 1) / 2 % 2 != 0 {
        d = P - d
    }
    (if r == n { d } else { 0 }, idx, cols)
}
fn eval(q: &[i64], t: i64) -> i64 {
    q.iter()
        .rev()
        .fold(0, |x, &v| (mul(x, t) + v).rem_euclid(P))
}
fn main() {
    for (d, k, s) in [
        (21, 26, include_str!("j21read.log")),
        (23, 14, include_str!("j23read.log")),
    ] {
        let a = read(s);
        let mut ps = vec![];
        for l in include_str!("jfinite.log")
            .lines()
            .filter(|s| s.starts_with(&format!("d {d} rows ")))
        {
            let (b, q) = l.split_once(" polynomial ").unwrap();
            let (r, c) = b.split_once(" cols ").unwrap();
            let rr = &ints(r)[1..];
            let cc = ints(c);
            let f = ints(q.split_once(" gcd").unwrap().0);
            assert_eq!((rr.len(), cc.len()), (k, k));
            let mut unit = None;
            let mut killed = false;
            for j in 0..=k {
                let t = -109 - j as i64;
                let z = eval(&f, t);
                let mut m = at(&a, rr, &cc, t);
                let y = piv(m.clone()).0;
                if z != 0 {
                    let w = mul(y, inv(z));
                    assert_ne!(w, 0);
                    assert_eq!(unit.get_or_insert(w), &w);
                    if !killed {
                        m[0] = m[1].clone();
                        assert_eq!(piv(m).0, 0);
                        killed = true;
                    }
                } else {
                    assert_eq!(y, 0)
                }
            }
            assert!(killed);
            ps.push(f);
        }
        let b = ps.iter().map(Vec::len).max().unwrap();
        let mut z = vec![];
        for f in &ps {
            for i in 0..b {
                let mut r = vec![0; 2 * b];
                r[i..i + f.len()].copy_from_slice(f);
                z.push(r)
            }
        }
        let n = piv(z.clone()).1.len();
        z.push({
            let mut r = vec![0; b * 2];
            r[0] = 1;
            r
        });
        assert_eq!(piv(z).1.len(), n);
        println!("theta {d} {} polynomials matched at {} points, Bezout constant in shift span of rank {n}; row mutations rejected",ps.len(),k+1);
    }
    let s = include_str!("j19jet.log")
        .lines()
        .filter(|s| !s.contains(" 27168504291 "))
        .collect::<Vec<_>>()
        .join("\n");
    let a = read(&s);
    assert_eq!(a.len(), 10);
    for t in [27, mul(1899, inv(35))] {
        let (_, r, c) = piv(at(
            &a,
            &(0..10).collect::<Vec<_>>(),
            &(0..12).collect::<Vec<_>>(),
            t,
        ));
        assert_eq!(r.len(), 7);
        let d = piv(at(&a, &r, &c, t)).0;
        assert_ne!(d, 0);
        println!("theta 19 retained t={t} rows {r:?} cols {c:?} det {d}");
    }
}
