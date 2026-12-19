use std::collections::BTreeMap as M;
type W = [i32; 5];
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
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn main() {
    let mut wedge = vec![Ch::new(); 8];
    wedge[0].insert([0; 5], 1);
    for i in 0..32 {
        let s = std::array::from_fn(|j| if i >> j & 1 == 0 { 1 } else { -1 });
        for k in (1..=7).rev() {
            let (a, b) = wedge.split_at_mut(k);
            for (&w, &n) in &a[k - 1] {
                *b[0].entry(add(w, s)).or_default() += n
            }
        }
    }
    let mut sym = vec![Ch::new(); 4];
    sym[0].insert([0; 5], 1);
    for i in -5i32..=5 {
        let mut v = [0; 5];
        if i != 0 {
            v[i.unsigned_abs() as usize - 1] = 2 * i.signum()
        }
        for k in 1..=3 {
            let (a, b) = sym.split_at_mut(k);
            for (&w, &n) in &a[k - 1] {
                *b[0].entry(add(w, v)).or_default() += n
            }
        }
    }
    let rho = [9, 7, 5, 3, 1];
    let count = |d: usize, r: usize, h: W| {
        let mut c = 0;
        for (&w, &n) in &sym[r] {
            let (q, f) = sort(add(add(w, h), rho), true);
            if f != 0 {
                for (&u, &m) in &wedge[32 - d] {
                    let (y, g) = sort(add(q, u), true);
                    if y == rho {
                        c += n * m * f * g
                    }
                }
            }
        }
        c
    };
    for d in [25, 27] {
        let mut tt = 0;
        let mut gg = 0;
        for r in 0..=(32 - d) / 2 {
            let b = d + 2 * r;
            let a = [[3; 5], [3, 3, 1, 1, 1]].map(|w| count(b, r, w));
            tt += a[0] + a[1];
            let mut v = [0; 4];
            for (j, w) in [[2; 5], [2, 2, 0, 0, 0], [1; 5], [0; 5]]
                .into_iter()
                .enumerate()
            {
                let t = b + [1, 1, 2, 3][j];
                if t <= 32 {
                    v[j] = count(t, r, w)
                }
            }
            if r == 1 {
                gg = v[0] + v[1] - v[2] + v[3]
            }
            println!("theta {d} order {r} inputs {a:?} incoming {v:?}");
        }
        println!("total {tt} gauges >= {gg}");
        assert_eq!((tt, gg), if d == 25 { (10, 2) } else { (4, 1) });
    }
}
