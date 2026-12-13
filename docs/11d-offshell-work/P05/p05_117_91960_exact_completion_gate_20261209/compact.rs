use std::collections::BTreeMap as B;
type W<const N: usize> = [i32; N];
type C<const N: usize> = B<W<N>, i64>;
fn add<const N: usize>(x: &mut C<N>, y: &C<N>, k: i64) {
    for (&a, &v) in y {
        let q = x.get(&a).copied().unwrap_or(0) + k * v;
        if q == 0 {
            x.remove(&a);
        } else {
            x.insert(a, q);
        }
    }
}
fn prod<const N: usize>(x: &C<N>, y: &C<N>) -> C<N> {
    let mut q = C::new();
    for (&a, &u) in x {
        for (&b, &v) in y {
            let w: W<N> = std::array::from_fn(|i| a[i] + b[i]);
            *q.entry(w).or_default() += u * v;
        }
    }
    q.retain(|_, v| *v != 0);
    q
}
fn vecs<const N: usize>() -> Vec<W<N>> {
    let mut v = vec![[0; N]];
    for i in 0..N {
        for a in [2, -2] {
            let mut w = [0; N];
            w[i] = a;
            v.push(w);
        }
    }
    v
}
fn ext<const N: usize>(v: &[W<N>], d: usize) -> C<N> {
    let mut a = vec![C::new(); d + 1];
    a[0].insert([0; N], 1);
    for &w in v {
        for j in (1..=d).rev() {
            let s: C<N> = a[j - 1]
                .iter()
                .map(|(u, &v)| (std::array::from_fn(|i| u[i] + w[i]), v))
                .collect();
            add(&mut a[j], &s, 1);
        }
    }
    a.pop().unwrap()
}
fn spin<const N: usize>() -> C<N> {
    (0usize..1 << N)
        .map(|m| {
            (
                std::array::from_fn(|i| if m >> i & 1 == 0 { 1 } else { -1 }),
                1,
            )
        })
        .collect()
}
fn perm<const N: usize>(v: &mut [usize; N], i: usize, s: i64, a: &mut Vec<([usize; N], i64)>) {
    if i == N {
        a.push((*v, s));
        return;
    }
    for j in i..N {
        v.swap(i, j);
        perm(v, i + 1, if i == j { s } else { -s }, a);
        v.swap(i, j);
    }
}
fn decomp<const N: usize>(x: &C<N>) -> C<N> {
    let mut permutations: Vec<([usize; N], i64)> = vec![];
    perm(&mut std::array::from_fn(|i| i), 0, 1, &mut permutations);
    let rho: W<N> = std::array::from_fn(|i| (2 * (N - i) - 1) as i32);
    let mut out = C::new();
    for &v in x.keys() {
        if v[N - 1] < 0 || v.windows(2).any(|z| z[0] < z[1]) {
            continue;
        }
        let mut m = 0;
        for (p, s) in &permutations {
            for e in 0usize..1 << N {
                let w = std::array::from_fn(|i| {
                    v[i] + rho[i]
                        - if e >> i & 1 == 0 {
                            rho[p[i]]
                        } else {
                            -rho[p[i]]
                        }
                });
                m += s
                    * if e.count_ones() % 2 == 0 { 1 } else { -1 }
                    * x.get(&w).copied().unwrap_or(0);
            }
        }
        assert!(m >= 0);
        if m != 0 {
            out.insert(v, m);
        }
    }
    out
}
fn dim<const N: usize>(v: W<N>) -> i128 {
    let r: [i128; N] = std::array::from_fn(|i| (2 * (N - i) - 1) as i128);
    let (mut n, mut d) = (1, 1);
    for i in 0..N {
        let x = i128::from(v[i]) + r[i];
        n *= x;
        d *= r[i];
        for j in i + 1..N {
            let y = i128::from(v[j]) + r[j];
            n *= x * x - y * y;
            d *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(n % d, 0);
    n / d
}
fn sym<const N: usize>(v: &[W<N>], d: usize) -> C<N> {
    let mut a = vec![C::new(); d + 1];
    a[0].insert([0; N], 1);
    for &w in v {
        for j in 1..=d {
            let z: C<N> = a[j - 1]
                .iter()
                .map(|(x, &r)| (std::array::from_fn(|i| x[i] + w[i]), r))
                .collect();
            add(&mut a[j], &z, 1);
        }
    }
    a.pop().unwrap()
}
fn main() {
    let v = vecs::<5>();
    let (a, b, c, e, f) = (sym(&v, 1), sym(&v, 2), sym(&v, 3), sym(&v, 5), sym(&v, 6));
    let mut t = prod(&e, &b);
    add(&mut t, &prod(&f, &a), -1);
    add(&mut t, &prod(&c, &b), -1);
    add(&mut t, &prod(&b, &a), 1);
    assert_eq!(decomp(&t), C::from([([10, 4, 0, 0, 0], 1)]));
    assert_eq!(t.values().sum::<i64>(), 91960);
    println!(
        "PASS exact B5 character h5*h2 - h6*h1 - h3*h2 + h2*h1, weight [10,4,0,0,0], dimension 91960"
    );
    let mut bands = B::<i32, C<4>>::new();
    for (w, v) in t {
        assert_eq!(w[0] % 2, 0);
        bands
            .entry(w[0] / 2)
            .or_default()
            .insert(w[1..].try_into().unwrap(), v);
    }
    assert_eq!(
        bands.keys().copied().collect::<Vec<_>>(),
        [-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5]
    );
    for mu in 0..=5 {
        assert_eq!(bands[&mu], bands[&-mu]);
        let d = decomp(&bands[&mu]);
        let mut s = 0;
        println!("absolute boost {mu}");
        for (w, m) in d {
            let z = dim(w);
            s += z * i128::from(m);
            println!("  B4 doubled {w:?} dim {z} multiplicity {m}");
        }
        assert_eq!(s, i128::from(bands[&mu].values().sum::<i64>()));
        println!("  total {s}");
    }
}
