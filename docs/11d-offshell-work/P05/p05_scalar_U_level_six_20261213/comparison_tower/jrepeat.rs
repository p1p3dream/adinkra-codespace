const P: i64 = 2147483647;
type Poly = Vec<i64>;
fn inv(x: i64) -> i64 {
    let (mut z, mut y) = (1, x);
    for i in 0..31 {
        if (P - 2) >> i & 1 != 0 {
            z = z * y % P;
        }
        y = y * y % P;
    }
    assert_eq!(z * x % P, 1);
    z
}
fn trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Poly, b: &Poly) -> (Poly, Poly) {
    trim(&mut a);
    let z = inv(*b.last().unwrap());
    let mut q = vec![0; a.len().saturating_add(1).saturating_sub(b.len())];
    while a.len() >= b.len() {
        let j = a.len() - b.len();
        let x = a[a.len() - 1] * z % P;
        q[j] = x;
        for (i, &v) in b.iter().enumerate() {
            a[i + j] = (a[i + j] - v * x).rem_euclid(P);
        }
        trim(&mut a);
    }
    (q, a)
}
fn gcd(mut a: Poly, mut b: Poly) -> Poly {
    trim(&mut b);
    while !b.is_empty() {
        let r = div(a, &b).1;
        a = b;
        b = r;
    }
    let z = inv(*a.last().unwrap());
    for x in &mut a {
        *x = *x * z % P;
    }
    a
}
fn charpoly(a: &[i64], n: usize) -> Poly {
    let mut c = vec![1];
    let mut b = vec![0; n * n];
    for i in 0..n {
        b[n * i + i] = 1;
    }
    for j in 1..=n {
        let mut t = vec![0; n * n];
        for i in 0..n {
            for k in 0..n {
                for l in 0..n {
                    t[n * i + l] = (t[n * i + l] + a[n * i + k] * b[n * k + l]) % P;
                }
            }
        }
        let d = (-(0..n).map(|i| t[n * i + i]).sum::<i64>()).rem_euclid(P) * inv(j as i64) % P;
        c.push(d);
        for i in 0..n {
            t[n * i + i] = (t[n * i + i] + d) % P;
        }
        b = t;
    }
    assert!(b.iter().all(|&v| v == 0));
    c.reverse();
    c
}
fn eval(a: &Poly, x: i64) -> i64 {
    a.iter().rev().fold(0, |u, y| (x * u + y) % P)
}
fn det(a: &[i64], n: usize, t: i64) -> i64 {
    let mut b = (0..n * n)
        .map(|i| (if i / n == i % n { t } else { 0 } - a[i]).rem_euclid(P))
        .collect::<Vec<_>>();
    let mut v = 1;
    for i in 0..n {
        let Some(j) = (i..n).find(|j| b[j * n + i] != 0) else {
            return 0;
        };
        if i != j {
            v = P - v;
            for h in i..n {
                b.swap(i * n + h, j * n + h);
            }
        }
        v = v * b[i * n + i] % P;
        let z = inv(b[i * n + i]);
        for k in i + 1..n {
            let y = b[k * n + i] * z % P;
            for j in i..n {
                b[k * n + j] = (b[k * n + j] - y * b[i * n + j]).rem_euclid(P);
            }
        }
    }
    v
}
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    for s in include_str!("jmargin.log")
        .lines()
        .filter(|s| s.contains("risk true"))
    {
        let r = ints(s);
        if [0, 2113396605].contains(&r[0]) {
            continue;
        }
        let p = include_str!("g_groups.log")
            .lines()
            .find(|s| s.starts_with(&format!("family 7 factor [{},", r[0])))
            .unwrap();
        let (f, u) = p.split_once(" support ").unwrap();
        let q = ints(f)[1..].to_vec();
        assert_eq!(&ints(u)[6..], &r[1..6]);
        let a = include_str!("g_pencil.log")
            .lines()
            .find(|s| s.starts_with(&format!("type 7 {:?} ", &r[1..6])))
            .unwrap();
        let a = ints(a);
        let d = a[8] as usize;
        let w = charpoly(&a[9..9 + d * d], d);
        let (e, z) = div(w, &q);
        assert!(z.is_empty());
        let rep = gcd(e, q.clone());
        println!(
            "{:?} price {} charpoly {d} factor degree {} repeat {} {:?}",
            &r[1..6],
            r[6],
            q.len() - 1,
            rep.len() - 1,
            rep
        );
    }
}
