// Exact resonances on the connected SO torus on flat L39.
use std::collections::BTreeMap;
fn gcd(a: i32, b: i32) -> i32 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn det([x, y]: [i32; 2], [u, v]: [i32; 2]) -> i32 {
    x * v - y * u
}
fn main() {
    let w = [[1, 0], [0, 1], [-1, -1], [-1, 1], [-1, -3]];
    assert!(include_str!("ten_m5flat.log")
        .lines()
        .nth(38)
        .unwrap()
        .ends_with("[[4, 0, 0, 3, 1], [0, 4, 0, -1, 1], [0, 0, 2, -1, -1]]"));
    for j in 0..2 {
        let v = w.map(|u| u[j]);
        assert_eq!(
            [
                4 * v[0] + 3 * v[3] + v[4],
                4 * v[1] - v[3] + v[4],
                2 * v[2] - v[3] - v[4]
            ],
            [0; 3]
        )
    }
    let mut max = 0;
    for i in 0..5 {
        for j in 0..i {
            let d = det(w[i], w[j]).abs();
            assert!(d > 0);
            max = max.max(d)
        }
    }
    println!("pair determinant max {max}; order cap {}", 3 * max);
    let mut classes = BTreeMap::new();
    for n in 2..=3 * max {
        for a in 0..n {
            for b in 0..n {
                if gcd(gcd(a, b), n) != 1 {
                    continue;
                }
                let m = w.map(|[u, v]| (u * a + v * b).rem_euclid(n));
                let mut zeros = [0, 0];
                for mask in 0..16 {
                    let t = (0..5)
                        .map(|j| m[j] * (1 - 2 * ((mask >> j) & 1)))
                        .sum::<i32>()
                        .rem_euclid(2 * n);
                    if t == 0 {
                        zeros[0] += 1
                    }
                    if t == n {
                        zeros[1] += 1
                    }
                }
                let s =
                    2 * m.iter().filter(|&&u| u == 0).count() as i32 + *zeros.iter().min().unwrap();
                for l in 1..=n / 2 {
                    let mut v = vec![];
                    for i in 0..5 {
                        if m[i] == l {
                            v.push(w[i])
                        } else if m[i] == n - l {
                            v.push(w[i].map(|x| -x))
                        }
                    }
                    let q = v.len() as i32;
                    let need = if 2 * l == n {
                        if q < 2 {
                            continue;
                        }
                        2 * q - 3
                    } else {
                        if q < 3 || !v.iter().all(|&x| v.iter().any(|&y| det(x, y) > 0)) {
                            continue;
                        }
                        q - 2
                    };
                    let mut y = m.map(|u| u.min(n - u));
                    y.sort();
                    assert!(s >= need, "{m:?} mod {n} phase {l} order {s} vs {need}");
                    *classes.entry((n, l, y, q, s, need)).or_insert(0) += 1
                }
            }
        }
    }
    for (k, n) in classes {
        println!("(N,l,profile,q,order,need)={k:?} x{n}")
    }
}
