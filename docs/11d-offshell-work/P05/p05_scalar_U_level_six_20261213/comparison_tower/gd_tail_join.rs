fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
type X = Vec<i128>;
fn scale(x: &mut X) {
    let d = x.iter().fold(0, |d, n| gcd(d, n.abs()));
    if d != 0 {
        for y in x {
            *y /= d
        }
    }
}
fn readf(s: &str, name: &str) -> Vec<X> {
    s.lines()
        .filter(|l| l.starts_with(name))
        .map(|l| {
            l.split_once('[')
                .unwrap()
                .1
                .trim_end_matches(']')
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect()
}
fn kernel(v: &[X]) -> Vec<X> {
    let n = v.len();
    let w = v[0].len();
    let mut r = v.to_vec();
    for (i, x) in r.iter_mut().enumerate() {
        assert_eq!(x.len(), w);
        x.resize(w + n, 0);
        x[w + i] = 1
    }
    let mut k = 0;
    for c in (0..w).rev() {
        let Some(j) = (k..n)
            .filter(|&i| r[i][c] != 0)
            .min_by_key(|&i| r[i][c].abs())
        else {
            continue;
        };
        r.swap(k, j);
        for i in k + 1..n {
            let b = r[i][c];
            if b == 0 {
                continue;
            }
            let a = r[k][c];
            let d = gcd(a.abs(), b.abs());
            for j in 0..n + w {
                r[i][j] = r[i][j] * (a / d) - r[k][j] * (b / d)
            }
            scale(&mut r[i]);
        }
        k += 1
    }
    let out: Vec<X> = r[k..].iter().map(|x| x[w..].to_vec()).collect();
    for a in &out {
        assert!(a.iter().any(|&x| x != 0));
        for j in 0..w {
            assert_eq!((0..n).map(|i| v[i][j] * a[i]).sum::<i128>(), 0)
        }
    }
    out
}
fn main() {
    let a = std::fs::read_to_string("gd_tail_exact.log").unwrap();
    let b = std::fs::read_to_string("gd_tail_stitch.log").unwrap();
    let c = std::fs::read_to_string("gd_ten_exact.log").unwrap();
    let v = readf(&b, "r9 k5 D0 ");
    println!("r9 k5 rank {} {:?}", v.len() - kernel(&v).len(), kernel(&v));
    for (t, k, p, w) in [
        (7, 7, vec!["r8 k6 ", "r9 k7 "], 4usize),
        (10, 4, vec!["r10 k2 ", "r11 k3 ", "r12 k4 "], 9),
    ] {
        let mut r = if t == 7 {
            readf(&b, "r7 k7 D0 ")
        } else {
            readf(
                &c.lines()
                    .filter(|l| l.starts_with(|x: char| x.is_ascii_digit()))
                    .collect::<Vec<_>>()
                    .join("\n"),
                "",
            )
        };
        let mut stamps = vec![1; r.len()];
        for q in &mut r {
            q.resize(w + 4, 0);
        }
        let mut alt = r.clone();
        for pre in p {
            for l in a.lines().filter(|l| l.starts_with(pre)) {
                let m = l.split_whitespace().nth(2).unwrap();
                let (d, new) = if pre == "r10 k2 " {
                    (1, vec![0; 4])
                } else {
                    let h = if pre.starts_with("r8 ") || pre.starts_with("r11 ") {
                        1
                    } else {
                        2
                    };
                    let s = b
                        .lines()
                        .find(|s| s.starts_with(&format!("r{t} k{k} D{h} {m} ")))
                        .unwrap();
                    let n: i128 = s
                        .split_whitespace()
                        .nth(4)
                        .unwrap()
                        .trim_start_matches('/')
                        .parse()
                        .unwrap();
                    assert_eq!(n, 4 * (2 * k + 7) * (2 * k + 7 + 2 * h));
                    (n, readf(s, "")[0].clone())
                };
                let mut x = new;
                let mut y = readf(l, "")[0].clone();
                y.resize(w, 0);
                x.extend(y.iter().map(|i| i * d));
                alt.push(x.clone());
                if d != 1 {
                    for i in 0..4 {
                        alt.last_mut().unwrap()[i] *= -1;
                    }
                }
                let g = x.iter().fold(0, |n, i| gcd(n, i.abs()));
                assert_eq!(d % gcd(g, d), 0);
                r.push(x);
                stamps.push(d)
            }
        }
        let mut v = kernel(&r);
        for z in &mut v {
            for (i, c) in z.iter_mut().enumerate() {
                *c *= stamps[i]
            }
            scale(z);
        }
        let rt: Vec<_> = (0..w + 4)
            .map(|i| r.iter().map(|x| x[i]).collect::<X>())
            .collect();
        let right = kernel(&rt);
        assert_eq!(right.len() + r.len(), v.len() + w + 4);
        println!(
            "from {t} {}x{} exact rank {} left {v:?} right {right:?}",
            r.len(),
            w + 4,
            r.len() - v.len()
        );
        alt.last_mut().unwrap()[0] += 1;
        assert!(v.iter().any(|x| *x.last().unwrap() != 0));
        let rr = v.iter().find(|x| *x.last().unwrap() != 0).unwrap();
        assert_ne!(rr[rr.len() - 1], 0);
    }
}
