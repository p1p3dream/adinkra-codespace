// No producer imports. Direct complementary-mask spin pairing and descending
// colexicographic elimination in another characteristic.
type V = [i64; 32];
const P: i64 = 65537;
fn s(i: usize) -> i64 {
    1 - 2 * (i.count_ones() % 2) as i64
}
fn orient(i: usize) -> i64 {
    let mut a = 1;
    for j in 0..5 {
        if i & (1 << j) != 0 {
            a *= -s(i & ((1 << j) - 1)) * s((!i) & ((1 << j) - 1));
        }
    }
    a
}
fn bil(x: &V, y: &V) -> i64 {
    (0..32).map(|i| x[i] * y[31 - i] * orient(i)).sum()
}
fn jbar(x: &V) -> V {
    std::array::from_fn(|i| s(i & 10) * x[31 - i])
}
// Strip the factor i on the five imaginary spatial axes and on time.
fn g(a: usize, x: &V) -> V {
    std::array::from_fn(|i| {
        if a == 10 {
            s(i) * x[i]
        } else {
            let m = 1 << (a % 5);
            s(i & (m - 1)) * x[i ^ m] * if a >= 5 && i & m == 0 { -1 } else { 1 }
        }
    })
}
fn pure(x: &V) -> bool {
    (0..11).all(|i| bil(x, &g(i, x)) == 0)
}
fn inv(x: i64) -> i64 {
    let (mut a, mut b, mut u, mut v) = (x, P, 1, 0);
    while b != 0 {
        let q = a / b;
        (a, b, u, v) = (b, a - q * b, v, u - q * v);
    }
    assert_eq!(a, 1);
    u.rem_euclid(P)
}
fn cubic(x: &V, r: &mut [i64]) {
    let mut z = 0;
    for i in 0..32 {
        for j in 0..=i {
            for k in 0..=j {
                r[z] = x[i] * x[j] * x[k];
                z += 1;
            }
        }
    }
    assert_eq!(z, r.len())
}
fn main() {
    let v: Vec<V> = include_str!("pure-lines.tsv")
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|n| n.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    assert_eq!(v.len(), 5632);
    for a in 0..32 {
        let mut e = [0; 32];
        e[a] = 1;
        for b in 0..11 {
            let u = g(b, &e);
            let sign = if b < 5 { 1 } else { -1 };
            assert_eq!(jbar(&u), g(b, &jbar(&e)).map(|x| x * sign));
            assert_eq!(g(b, &u), e.map(|x| if b == 10 { x } else { x * sign }));
            for c in 0..b {
                assert_eq!(g(c, &u), g(b, &g(c, &e)).map(|x| -x));
            }
        }
        let mut f = [0; 32];
        f[31 - a] = 1;
        assert_eq!(bil(&jbar(&e), &jbar(&f)), -bil(&e, &f));
    }
    let mut bad = 0;
    for pair in v.chunks_exact(2) {
        assert_eq!(jbar(&pair[0]), pair[1]);
        assert_eq!(jbar(&pair[1]), pair[0]);
        for x in pair {
            assert!(pure(x));
            assert!(x.iter().all(|n| n.abs() <= 1));
            let mut y = *x;
            let i = x.iter().position(|&a| a != 0).unwrap();
            y[31 - i] += 1;
            bad += usize::from(!pure(&y));
        }
    }
    assert_eq!(bad, 5632);
    println!("11 real Clifford axes and conjugation checked; 2816 conjugate pairs; {bad} impure mutations caught");
    let mut basis = vec![Vec::<(usize, i64)>::new(); 5984];
    let mut row = vec![0; 5984];
    let mut seen = 0;
    for x in &v {
        cubic(x, &mut row);
        for i in (0..row.len()).rev() {
            let a = row[i].rem_euclid(P);
            if a == 0 {
                continue;
            }
            if basis[i].is_empty() {
                let scale = inv(a);
                for k in 0..=i {
                    let b = (scale * row[k]).rem_euclid(P);
                    if b != 0 {
                        basis[i].push((k, b))
                    }
                }
                seen += 1;
                break;
            }
            for &(k, b) in &basis[i] {
                row[k] -= a * b
            }
        }
    }
    assert_eq!(seen, 5632);
    println!("descending colex rank {seen}/5984 mod {P}; missing 352 = 11 x 32");
    let unit = 1i64 << 32;
    let removed = (seen as i64) * (unit / 2);
    let left = 5146 * unit - removed;
    assert_eq!(left, 2330 * unit);
    println!(
        "deleted {removed}, retained {left} per side; retained fibre {}, auxiliary {}",
        left + 88,
        left - 495
    );
}
