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
fn back(x: W, c: &mut Ch, a: i64, j: usize, v: &mut W) {
    if j == 5 {
        plus(c, *v, -a);
        return;
    }
    for i in (if j < 4 { x[j + 1] } else { -x[4] }..=x[j]).step_by(2) {
        v[j] = i;
        back(x, c, a, j + 1, v)
    }
}
fn invert(mut c: Ch) -> Ch {
    let mut r = Ch::new();
    while let Some((&u, &n)) = c.last_key_value() {
        if n == 0 {
            c.remove(&u);
            continue;
        }
        assert!(u[4] >= 0);
        r.insert(u, n);
        back(u, &mut c, n, 0, &mut [0; 5]);
    }
    r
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
fn num(s: &str) -> Vec<i64> {
    s.split(|x: char| !x.is_ascii_digit() && x != '-')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn label(a: &[i64]) -> W {
    std::array::from_fn(|i| a[i] as i32)
}
fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn p(w: W) -> i64 {
    (0..5).map(|i| i64::from(w[i] + 8 - 2 * i as i32)).product()
}
fn main() {
    let mut a = M::<W, Ch>::new();
    let mut rows = 0;
    for s in include_str!("c1_prices.log").lines() {
        let z = num(s);
        if s.starts_with("bound ") {
            assert!(z[5] > 0);
            a.insert(label(&z), Ch::new());
        } else {
            rows += 1;
            for e in z[5..].chunks(6) {
                a.get_mut(&label(e)).unwrap().insert(label(&z), e[5]);
            }
        }
    }
    assert_eq!((a.len(), rows), (166, 792));
    let mut f = Ch::from([([0; 5], 1)]);
    let mut g = Ch::from([([0; 5], -8)]);
    for x in (0..32usize).filter(|x| x.count_ones() % 2 == 1) {
        let old = g.clone();
        for (w, n) in f.clone() {
            let u = sum(w, wt(x));
            plus(&mut f, u, n);
            plus(&mut g, u, n + old[&w]);
        }
    }
    g.retain(|_, n| *n != 0);
    assert_eq!(f.values().sum::<i64>(), 65536);
    let mut opp = Ch::new();
    let masks: Vec<_> = (0..32usize)
        .filter(|x| x.count_ones() % 2 == 0)
        .map(wt)
        .collect();
    for m in 0..65536usize {
        let w = (0..16)
            .filter(|i| m >> i & 1 == 1)
            .fold([0; 5], |v, i| sum(v, masks[i]));
        plus(&mut opp, w, 8 - i64::from(m.count_ones()));
    }
    opp.retain(|_, v| *v != 0);
    assert_eq!(g, opp);
    let mut scale = 1;
    let mut data = M::new();
    for (&x, m) in &a {
        let mut y = Ch::from([(x, 1)]);
        if x[4] > 0 {
            let mut z = x;
            z[4] *= -1;
            y.insert(z, 1);
        }
        let ordinary = prod(&y, &f);
        assert_eq!(&invert(ordinary), m);
        let mut t = prod(&y, &g);
        t.retain(|u, _| u[0] % 2 != 0);
        for (&u, &n) in &t {
            let mut v = u;
            v[4] *= -1;
            assert_eq!(t[&v], -n);
            let r = p(u).abs();
            scale = scale / gcd(scale, r) * r;
        }
        data.insert(x, t);
    }
    println!("scale {scale}");
    let mut s = Ch::new();
    let mut holes = 0;
    for (x, mut t) in data {
        for (&u, n) in &mut t {
            assert_eq!(scale % p(u), 0);
            *n *= scale / p(u);
        }
        let b = invert(t.clone());
        for (&u, &n) in &b {
            assert_eq!(coeff(&t, u), n);
            if !a[&x].contains_key(&u) {
                holes += 1;
            }
        }
        let l = i128::from(*b.get(&[1; 5]).unwrap_or(&0)) * 10395;
        assert_eq!(l % i128::from(scale), 0);
        let q = (l / i128::from(scale)) as i64;
        s.insert(x, q);
        println!("trace {x:?} {q} {b:?}");
    }
    let z = s[&[0; 5]];
    let d = s[&[2, 0, 0, 0, 0]];
    let a = s[&[1; 5]] + s[&[3, 1, 1, 1, 1]];
    let c = s[&[2, 2, 0, 0, 0]] + s[&[2, 2, 2, 0, 0]];
    assert_eq!(
        [
            2 * a,
            2 * a + z,
            2 * a + 2 * z,
            2 * a + 2 * z + d,
            2 * a + 3 * z + d,
            4 * c
        ],
        [48, 3, -42, 18, -27, -52]
    );
    println!("empty pairs {holes} controls a {a} singlet {z} vector {d} three {c}");
}
