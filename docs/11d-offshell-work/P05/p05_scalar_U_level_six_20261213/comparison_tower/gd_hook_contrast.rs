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
    let v = readf(include_str!("gd_hook_lift.log"), "shape 22 ");
    let mut a = v.clone();
    for row in &mut a {
        row.pop();
    }
    let l = kernel(&a);
    let r = kernel(&v);
    println!("22 left {l:?} aug left {r:?}");
    for w in l {
        let e: i128 = w.iter().zip(&v).map(|(x, y)| x * y[8]).sum();
        println!("scaled residual {e} physical /60");
    }
}
