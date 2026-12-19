include!("h_factors.rs");
fn eval(v: &[i64], x: i64) -> i64 {
    v.iter().rev().fold(0, |t, y| (x * t + y) % P).rem_euclid(P)
}
fn interp(mut y: Poly) -> Poly {
    let n = y.len();
    for k in 1..n {
        let a = inv(k as i64);
        for i in (k..n).rev() {
            y[i] = (y[i] - y[i - 1]) * a % P;
        }
    }
    for j in (0..n - 1).rev() {
        for i in j..n - 1 {
            y[i] = (y[i] - y[i + 1] * (j as i64)) % P;
        }
    }
    for x in &mut y {
        *x = x.rem_euclid(P);
    }
    trim(&mut y);
    y
}
fn pw(mut x: i64, mut n: usize) -> i64 {
    let mut y = 1;
    while n > 0 {
        if n & 1 != 0 {
            y = y * x % P;
        }
        x = x * x % P;
        n >>= 1;
    }
    y
}
// Nonvanishing leading coefficients required at interpolation points.
fn res(mut a: Poly, mut b: Poly) -> i64 {
    let mut c = 1;
    loop {
        let m = a.len() - 1;
        let n = b.len() - 1;
        if n == 0 {
            return (c * pw(b[0], m) % P).rem_euclid(P);
        }
        if m * n % 2 == 1 {
            c = -c;
        }
        let z = b[n];
        if m >= n {
            let d = inv(z);
            for k in (n..=m).rev() {
                let f = a[k] * d % P;
                for j in 0..n {
                    a[k - n + j] = (a[k - n + j] - f * b[j]) % P;
                }
            }
            a.truncate(n);
            trim(&mut a);
            if a.is_empty() {
                return 0;
            }
        }
        c = c * pw(z, m + 1 - a.len()) % P;
        std::mem::swap(&mut a, &mut b);
    }
}
fn syl(a: &[i64], b: &[i64]) -> i64 {
    let m = a.len() - 1;
    let n = b.len() - 1;
    let l = m + n;
    let mut v = vec![vec![0i64; l]; l];
    for (f, num, base) in [(a, n, 0), (b, m, n)] {
        for i in 0..num {
            for (j, &x) in f.iter().rev().enumerate() {
                v[i + base][i + j] = x;
            }
        }
    }
    let mut ans = 1;
    for j in 0..l {
        let Some(k) = (j..l).find(|&k| v[k][j] != 0) else {
            return 0;
        };
        if k != j {
            v.swap(j, k);
            ans = -ans;
        }
        let x = v[j][j].rem_euclid(P);
        ans = ans * x % P;
        let y = inv(x);
        for i in j + 1..l {
            let q = v[i][j] * y % P;
            for k in j..l {
                v[i][k] = (v[i][k] - q * v[j][k]) % P;
            }
        }
    }
    ans.rem_euclid(P)
}
fn main() {
    let data = data();
    let p = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
    let mut v = vec![];
    for (i, (_, (_, s, g, _, _))) in data.iter().enumerate() {
        if g.len() > 1 {
            v.push((i, tr(g)));
        }
        if s.len() > 1 {
            v.push((i + 166, s.iter().map(|x| vec![*x]).collect()));
        }
    }
    let mut k = 0;
    for (j, (y, b)) in v.iter().enumerate() {
        for (x, a) in &v[..j] {
            if x % 166 == y % 166 || (*x >= 166 && *y >= 166) {
                continue;
            }
            k += 1;
            if k % 4 != p {
                continue;
            }
            let d = (a.len() - 1) * (b[0].len() - 1) + (b.len() - 1) * (a[0].len() - 1);
            let mut values = vec![];
            for i in 0..=d {
                let t = 9973 + i as i64;
                let left: Poly = a.iter().map(|r| eval(r, t)).collect();
                let right: Poly = b.iter().map(|r| eval(r, t)).collect();
                assert!(left.last() != Some(&0) && right.last() != Some(&0));
                values.push(res(left, right));
            }
            let poly = interp(values);
            for z in [0, 1247] {
                let t = z + 9973;
                let left: Poly = a.iter().map(|r| eval(r, t)).collect();
                let right: Poly = b.iter().map(|r| eval(r, t)).collect();
                assert_eq!(eval(&poly, z), syl(&left, &right));
            }
            println!("res {x} {y} {d} {poly:?}");
        }
    }
    println!("all {k}");
}
