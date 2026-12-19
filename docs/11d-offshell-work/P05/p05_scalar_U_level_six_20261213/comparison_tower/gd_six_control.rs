include!("gd_linear.rs");
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn rank(mut a: Vec<Vec<i64>>) -> (usize, i64) {
    let mut n = 0;
    let mut piv = 1;
    let l = a.len();
    for i in (0..a[0].len()).rev() {
        let Some(k) = (n..l).find(|&k| a[k][i] != 0) else {
            continue;
        };
        if k != n {
            a.swap(k, n);
            piv = -piv
        }
        piv = piv * a[n][i] % P;
        let v = inv(a[n][i]);
        for k in n + 1..l {
            let c = a[k][i] * v % P;
            for j in 0..=i {
                a[k][j] = (a[k][j] - c * a[n][j] % P) % P
            }
        }
        n += 1;
    }
    (n, piv.rem_euclid(P))
}
fn dense(v: &[V], n: usize) -> Vec<Vec<i64>> {
    v.iter()
        .map(|x| {
            assert!(x.keys().all(|&i| i < n));
            (0..n).map(|i| x.get(&i).copied().unwrap_or(0)).collect()
        })
        .collect()
}
fn verify(rows: &[V], coeffs: &V) {
    let mut z = V::new();
    for (&i, &n) in coeffs {
        ax(&mut z, &rows[i], n)
    }
    assert!(z.is_empty());
}
fn load(t: &str, name: &str) -> String {
    std::fs::read_to_string(format!("{t}/gd6/{name}.txt")).unwrap()
}
fn list(x: &str) -> Vec<V> {
    x.split('{')
        .skip(1)
        .map(|s| parse(s.split_once('}').unwrap().0))
        .collect()
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let mut l = vec![V::new(); 61];
    for s in load(&t, "lower").lines() {
        let (j, r) = s.split_once(' ').unwrap();
        l[j.parse::<usize>().unwrap()] = parse(r)
    }
    let rel = parse(
        std::fs::read_to_string("gd_six_lower.log")
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .split_once('{')
            .unwrap()
            .1,
    );
    verify(&l, &rel);
    for (n, r) in [(57, 56), (61, 60)] {
        let mut mat = dense(&l[..n], 86);
        if n == 57 {
            for r in &mut mat {
                r.truncate(79)
            }
        }
        let w = rank(mat);
        println!("border {n} reverse {w:?}");
        assert_eq!(w.0, r)
    }
    let mut v = list(&load(&t, "top"));
    assert_eq!(v.len(), 43);
    let mut a = v.pop().unwrap();
    inc(&mut a, 41, -1);
    verify(&v, &a);
    let m = rank(dense(&v, 91));
    assert_eq!(m.0, 41);
    println!("top 42 reverse {m:?}");
    let q = list(&load(&t, "four"));
    assert_eq!(q.len(), 26);
    let z = list(&load(&t, "trace"));
    assert_eq!(z.len(), 12);
    let mut row = V::new();
    ax(&mut row, &q[23], inv(15 * 17));
    ax(&mut row, &q[24], -inv(15 * 19));
    for (&i, &n) in &z[11] {
        inc(&mut row, 33 + i, -n * inv(17 * 19) % P)
    }
    ax(&mut row, &q[25], -1);
    assert!(row.is_empty());
    for j in [23, 24] {
        let mut u = v.clone();
        ax(
            &mut u[41],
            &q[j],
            -2 * inv(if j == 23 { 15 * 17 } else { -15 * 19 }),
        );
        assert_eq!(rank(dense(&u, 91)).0, 42);
        println!("planted sign change in {j} detected");
    }
    // Null coordinates u,v and nine orthonormal transverse vectors. Harmonic power L^k and multiplier A^h.
    let mut cases = 0;
    for k in 0i128..=5 {
        for h in [1i128, 2] {
            for seed in 1i128..=9 {
                let b = 1 + seed;
                let d = seed - 3;
                let x: Vec<_> = (0..9).map(|i| (seed * i + 1) % 7 - 3).collect();
                let y: Vec<_> = (0..9).map(|i| (seed + i * i) % 5 - 2).collect();
                let dot =
                    |a: &[i128], b: &[i128]| a.iter().zip(b).map(|(i, j)| i * j).sum::<i128>();
                let c = 2i128;
                let w: Vec<_> = x.iter().map(|z| 2 * z).collect();
                let e = -dot(&x, &x);
                assert_eq!(2 * c * e + dot(&w, &w), 0);
                let m = c.pow(k as u32);
                let n = b.pow(h as u32);
                let u1 = b.pow((h - 1) as u32);
                let m1 = if k == 0 { 0 } else { c.pow((k - 1) as u32) };
                let rminus = d * u1 * m;
                let trace = if h == 1 { 0 } else { dot(&y, &y) * m };
                let s1 = (h - 1) * trace - 9 * rminus + k * u1 * m1 * dot(&y, &w);
                let s2 = h * (h - 1) * trace - 9 * h * rminus
                    + 2 * k * h * u1 * m1 * dot(&y, &w)
                    + n * (if k > 1 {
                        k * (k - 1) * c.pow((k - 2) as u32) * dot(&w, &w)
                    } else {
                        0
                    })
                    - 9 * k * n * m1 * e;
                let num = if h == 1 {
                    (k + 8) * (2 * k + 9) * rminus + (2 * k + 9) * s1 - s2
                } else {
                    (2 * k + 16) * (2 * k + 11) * rminus + 2 * (2 * k + 11) * s1
                        - 2 * s2
                        - (2 * k + 11) * trace
                };
                let lap_half = (h - 1) * (2 * b * d + dot(&y, &y)) * m
                    + h * k * u1 * m1 * (b * e + c * d + dot(&w, &y));
                assert_eq!(num, (2 * k + 7) * lap_half);
                cases += 1;
            }
        }
    }
    println!("{cases} polarization / Laplacian identities");
}
