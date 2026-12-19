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
    let s = std::fs::read_to_string("gd_tail_exact.log").unwrap();
    for (pre, r) in [("r11 k1 ", 2), ("r12 k2 ", 2), ("r12 k0 ", 1)] {
        assert_eq!(readf(&s, pre).len() - kernel(&readf(&s, pre)).len(), r);
    }
    for (first, chunks, rk) in [
        (5, vec!["r10 k2 ", "r11 k3 ", "r12 k4 "], 8),
        (5, vec!["r8 k6 ", "r9 k7 "], 3),
    ] {
        let mut x: Vec<X> = vec![];
        for pre in chunks {
            x.extend(readf(&s, pre));
        }
        let w = x.last().unwrap().len();
        for v in &mut x {
            v.resize(w, 0)
        }
        let b = kernel(&x);
        println!(
            "{} by {w} exact rank {} left {b:?}",
            x.len(),
            x.len() - b.len()
        );
        assert_eq!(x.len() - b.len(), rk);
        let a: Vec<X> = (0..w).map(|c| x.iter().map(|v| v[c]).collect()).collect();
        let k = kernel(&a);
        println!("right {k:?}");
        assert_eq!(k.len(), 1);
        let mut m = x.clone();
        m.last_mut().unwrap()[0] += 1;
        if k[0][0] == 0 {
            m.last_mut().unwrap()[0] -= 1;
            let i = k[0].iter().position(|&x| x != 0).unwrap();
            m.last_mut().unwrap()[i] += 1;
        }
        assert_eq!(kernel(&m).len() + 1, b.len());
        assert_eq!(kernel(&x[..x.len() - 1]).len() + 1, b.len());
        if w == 9 {
            assert_eq!(kernel(&x[..first]).len(), 0);
            let t: Vec<X> = x[first..9].iter().map(|r| r[6..].to_vec()).collect();
            assert_eq!(kernel(&t).len(), 1);
            println!("local 11/3 {:?}", kernel(&t));
        }
    }
}
