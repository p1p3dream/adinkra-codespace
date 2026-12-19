use std::collections::BTreeMap as M;
type K = [usize; 5];
type C = [i128; 2];
type T = M<K, C>;
fn put(z: &mut T, k: K, c: C) {
    let q = z.get(&k).copied().unwrap_or([0, 0]);
    let q = [q[0] + c[0], q[1] + c[1]];
    if q == [0, 0] {
        z.remove(&k);
    } else {
        z.insert(k, q);
    }
}
fn add(z: &mut T, t: &T, a: i128) {
    for (&k, &c) in t {
        put(z, k, [a * c[0], a * c[1]]);
    }
}
fn mul(a: C, b: C) -> C {
    [a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1]]
}
fn dy(a: usize) -> usize {
    (a + 5) % 10
}
fn canon(k: &mut K) -> i128 {
    if k[1] == k[2] || k[3] == k[4] {
        return 0;
    }
    let mut s = 1;
    if k[1] > k[2] {
        k.swap(1, 2);
        s = -s;
    }
    if k[3] > k[4] {
        k.swap(3, 4);
        s = -s;
    }
    s
}
fn op(t: &T, a: usize, b: usize) -> T {
    let mut z = T::new();
    for (&k, &v) in t {
        for j in 0..5 {
            let (e, s) = if k[j] == dy(b) {
                (a, 1)
            } else if k[j] == dy(a) {
                (b, -1)
            } else {
                continue;
            };
            let mut k = k;
            k[j] = e;
            let o = canon(&mut k) * s;
            put(&mut z, k, [o * v[0], o * v[1]]);
        }
    }
    z
}
fn cas(t: &T) -> T {
    let mut z = T::new();
    for a in 0..10 {
        for b in a + 1..10 {
            add(&mut z, &op(&op(t, dy(a), dy(b)), a, b), -1);
        }
    }
    z
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn main() {
    // Native marked split basis X1..X5,Y1..Y5,p. 4ell=c(X5-2Y5)-p.
    let ell = [(4, [0, 1]), (9, [0, -2]), (10, [-1, 0])];
    let mut t = T::new();
    for (a, x) in ell {
        for (b, y) in ell {
            for (c, w) in ell {
                let mut k = [a, b, 0, c, 0];
                let s = canon(&mut k);
                let q = mul(mul(x, y), w);
                put(&mut t, k, [s * q[0], s * q[1]]);
            }
        }
    }
    // This is 64 times the marked ell tensor (ell wedge X1)^2.
    assert!(t.keys().all(|k| k.contains(&0)));
    let values = [
        (54, 20),
        (320, 27),
        (770, 36),
        (210, 33),
        (1386, 40),
        (4410, 49),
    ];
    let mut parts = vec![];
    for (d, a) in values {
        let mut z = t.clone();
        let mut inv = 1;
        for (_, b) in values {
            if a == b {
                continue;
            }
            let mut y = cas(&z);
            add(&mut y, &z, -b);
            z = y;
            inv *= a - b;
        }
        assert!(!z.is_empty());
        let mut zero = cas(&z);
        add(&mut zero, &z, -a);
        assert!(zero.is_empty());
        let (k, x) = z.first_key_value().unwrap();
        println!(
            "dim {d} C2 {a}: {} terms; first {k:?} = ({},{}c)/{}",
            z.len(),
            x[0],
            x[1],
            64 * inv
        );
        parts.push((z, inv));
    }
    let mut lcm = 1;
    for (_, d) in &parts {
        lcm = lcm * d.abs() / gcd(lcm, *d);
    }
    let mut z = T::new();
    for (a, d) in parts {
        add(&mut z, &a, lcm / d);
    }
    assert_eq!(
        z,
        t.iter()
            .map(|(&k, &q)| (k, [lcm * q[0], lcm * q[1]]))
            .collect()
    );
    println!("PASS all six exact signed Casimir projections nonzero and sum to the marked tensor.");
}
