use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
fn main() {
    let f = load("one_flip.log");
    let mut n = Ch::new();
    let mut raw = Ch::new();
    for i in 0..32 {
        plus(&mut n, wt(i), 1);
        for j in i..32 {
            plus(&mut n, sum(wt(i), wt(j)), -1);
            for k in j..32 {
                plus(&mut raw, sum(sum(wt(i), wt(j)), wt(k)), 1);
            }
        }
    }
    for k in 0..11 {
        let v = std::array::from_fn(|j| {
            if j == k / 2 {
                if k % 2 == 0 {
                    2
                } else {
                    -2
                }
            } else {
                0
            }
        });
        plus(&mut n, v, 1);
        for i in 0..32 {
            plus(&mut n, sum(wt(i), v), -1);
        }
    }
    plus(&mut n, [0; 5], -1);
    for (&w, &a) in &raw {
        plus(&mut n, w, a);
    }
    assert_eq!(n.values().sum::<i64>(), 5146);
    let domain = prod(&f, &n);
    let input = prod(&f, &raw);
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    let k = [6, 6, 6, 4, 0];
    let j = [2, 2, 0, 0, 0];
    let mut pos = Vec::new();
    let mut sum = 1;
    let pick = [[2, 2, 2, 2, 0], [3, 1, 1, 1, 1], [4, 0, 0, 0, 0]];
    let mut used = vec![];
    let file = |path: &str| std::fs::read_to_string(path).unwrap();
    let slopes = file("slopes36960.log");
    let special = file("special36960.log");
    let lower = file("lower-special36960.log");
    let plane = file("plane36960.log");
    let mut gaps = vec![];
    for (&w, &n) in &domain {
        if w[4] < 0 {
            continue;
        }
        let mut u = prod(&Ch::from([(w, 1)]), &f0);
        if w[4] > 0 {
            let mut z = w;
            z[4] = -z[4];
            assert_eq!(domain[&z], n);
            for (mut v, m) in u.clone() {
                v[4] = -v[4];
                plus(&mut u, v, m);
            }
        }
        let d = coeff(&u, k);
        let e = coeff(&u, j);
        assert_eq!(d, interlace(u.clone(), k));
        assert_eq!(e, interlace(u, j));
        let read = |s: &str, label: &str| -> Vec<i64> {
            let start = format!("{label}{w:?} ");
            let lines = s
                .lines()
                .filter_map(|l| l.strip_prefix(&start))
                .collect::<Vec<_>>();
            assert_eq!(lines.len(), 1);
            lines[0]
                .split_whitespace()
                .filter_map(|x| x.parse().ok())
                .collect()
        };
        if d > 0 {
            pos.push(format!("{w:?}"));
            let p = read(&plane, "");
            let q = read(&slopes, "type ");
            assert_eq!(p[1], q[0]);
            assert_eq!(q[0], q[1] + q[3]);
            if q[3] > 0 {
                gaps.push((w, q[3]));
            }
        }
        let r = read(&special, "");
        assert_eq!(input[&w], r[0]);
        assert!(r[1] <= n);
        if e > 0 || pick.contains(&w) {
            if e < 0 {
                let a = read(&lower, "weight ");
                assert_eq!(a[..2], r[..2]);
                assert_eq!(a[2], a[0] - a[1]);
                used.push(w);
            }
            sum += e * (n - r[1]);
            if n > r[1] {
                println!("5:1 {w:?} upper {} weight {e} exact {}", n - r[1], e < 0);
            }
        }
    }
    assert_eq!(used, pick);
    assert_eq!(pos.join("\n") + "\n", file("positive36960.txt"));
    assert_eq!(pos.len(), 74);
    assert_eq!(gaps.len(), 5);
    let mut s = slopes.lines().filter(|l| l.starts_with("residual "));
    for &(_, d) in &gaps {
        let l = s.next().unwrap();
        let a = l
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter(|s| !s.is_empty())
            .map(|z| z.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let expected = if d == 1 {
            let m = a[0];
            assert_eq!(m % 2, 0);
            assert_eq!(a[2].abs(), 6);
            vec![m, m, a[2], m + 1, -5 * a[2] / 6]
        } else {
            assert_eq!(d, 2);
            vec![
                20, 20, 6, 21, -5, 82, 82, -24, 83, 20, 84, -6, 85, 5, 90, -24, 91, 20,
            ]
        };
        assert_eq!(a, expected);
    }
    assert_eq!(s.next(), None);
    println!(
        "positive support {}, residual {gaps:?}, common factor 6*x-5*(x+y)=x-5*y",
        pos.len()
    );
    println!("5:1 B5 adjoint upper bound {sum}");
    assert!(sum < 0);
}
fn interlace(mut v: Ch, k: W) -> i64 {
    let mut result = 0;
    while let Some((&w, &n)) = v.last_key_value() {
        if n == 0 {
            v.remove(&w);
            continue;
        }
        assert!(w[4] >= 0);
        if w == k {
            result = n;
        }
        for a in (w[1]..=w[0]).step_by(2) {
            for b in (w[2]..=w[1]).step_by(2) {
                for c in (w[3]..=w[2]).step_by(2) {
                    for d in (w[4]..=w[3]).step_by(2) {
                        for e in (-w[4]..=w[4]).step_by(2) {
                            plus(&mut v, [a, b, c, d, e], -n);
                        }
                    }
                }
            }
        }
    }
    result
}
fn coeff(x: &Ch, k: W) -> i64 {
    let r = [8, 6, 4, 2, 0];
    let mut v = 0;
    for mask in 0u32..32 {
        let z = std::array::from_fn(|i| r[i] + k[i] + 2 * (mask >> i & 1) as i32);
        let (u, t) = sort(z, false);
        if t == 0 {
            continue;
        }
        v += t
            * if mask.count_ones() % 2 == 0 { 1 } else { -1 }
            * x.get(&std::array::from_fn(|i| u[i] - r[i]))
                .copied()
                .unwrap_or(0);
    }
    v
}
