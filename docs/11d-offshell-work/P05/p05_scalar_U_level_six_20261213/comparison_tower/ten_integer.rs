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
    let mut keys = Ch::new();
    for l in include_str!("c1_prices.log")
        .lines()
        .filter(|s| s.starts_with("bound "))
    {
        let z = num(l);
        keys.insert(label(&z), z[5]);
    }
    // Stabilizer multiplicity of the incoming module, from its Euler character.
    let mut y = Ch::new();
    for (w, k) in [
        ([3; 5], 1),
        ([3, 3, 1, 1, 1], 1),
        ([2, 2, 0, 0, 0], -1),
        ([2; 5], -1),
        ([1; 5], 1),
        ([0; 5], -1),
    ] {
        back(w, &mut y, -k, 0, &mut [0; 5]);
    }
    let mut f = Ch::new();
    let mut g = Ch::new();
    let masks: Vec<_> = (0..32usize)
        .filter(|x| x.count_ones() % 2 == 0)
        .map(wt)
        .collect();
    for m in 0..65536usize {
        let w = (0..16)
            .filter(|i| m >> i & 1 == 1)
            .fold([0; 5], |v, i| sum(v, masks[i]));
        plus(&mut f, w, 1);
        plus(&mut g, w, 8 - i64::from(m.count_ones()));
    }
    let tot = prod(&y, &f);
    assert_eq!(
        tot.iter()
            .filter(|(w, _)| w[4] >= 0)
            .map(|(w, n)| (*w, *n))
            .collect::<Ch>(),
        keys
    );
    for (&w, &n) in &tot {
        let mut z = w;
        z[4] *= -1;
        assert_eq!(n, tot[&z]);
    }
    let mut data = M::new();
    let mut scale = 1;
    for &w in keys.keys() {
        let mut q = Ch::from([(w, 1)]);
        let mut z = w;
        z[4] *= -1;
        q.insert(z, 1);
        let mut t = prod(&q, &g);
        t.retain(|u, _| u[0] % 2 == 0);
        for (&u, &n) in &t {
            assert_ne!(u[4], 0);
            let mut v = u;
            v[4] *= -1;
            assert_eq!(t[&v], -n);
            let r = p(u).abs();
            scale = scale / gcd(scale, r) * r;
        }
        data.insert(w, t);
    }
    println!("scale {scale}");
    for (w, mut t) in data {
        for (&u, n) in &mut t {
            *n *= scale / p(u);
        }
        let mut b = invert(t.clone());
        b.retain(|u, _| u[4] > 0);
        let mut check = Ch::new();
        for (&u, &n) in &b {
            assert_eq!(coeff(&t, u), n);
            back(u, &mut check, -n, 0, &mut [0; 5]);
        }
        check.retain(|u, n| u[4] != 0 && *n != 0);
        assert_eq!(t, check);
        println!("even {w:?} {b:?}");
    }
}
