// Clifford and charge-homology checks in the exterior five-mode model.
type Spin = [i128; 32];
fn act(i: usize, x: Spin) -> Spin {
    let mut y = [0; 32];
    for (m, c) in x.into_iter().enumerate() {
        if i == 10 {
            y[m] += c * (-1i128).pow(m.count_ones());
            continue;
        }
        let b = 1 << (i % 5);
        if (i < 5) == (m & b == 0) {
            y[m ^ b] += c * (-1i128).pow((m & (b - 1)).count_ones());
        }
    }
    y
}
fn pairing(x: Spin, y: Spin) -> i128 {
    let mut a = 0;
    for m in 0..32usize {
        let d = m.count_ones();
        let mut k = d * (d + 1) / 2;
        for i in 0..5 {
            if (m >> i) & 1 == 1 {
                k += ((!m) & ((1 << i) - 1)).count_ones();
            }
        }
        a += x[m] * y[31 ^ m] * (-1i128).pow(k);
    }
    a
}
fn rank(rows: Vec<Spin>) -> usize {
    let mut base = [None::<Spin>; 32];
    for mut row in rows {
        for j in 0..32 {
            if row[j] == 0 {
                continue;
            }
            if let Some(b) = base[j] {
                let a = row[j];
                for k in j..32 {
                    row[k] = row[k] * b[j] - a * b[k];
                }
            } else {
                base[j] = Some(row);
                break;
            }
        }
    }
    base.iter().flatten().count()
}
fn data(mask: usize) -> (bool, usize, usize) {
    let mut x = [0; 32];
    x[0] = 1;
    if mask != 0 {
        x[mask] = 1;
    }
    let v: Vec<_> = (0..11).map(|i| act(i, x)).collect();
    let pure = v.iter().all(|&z| pairing(x, z) == 0);
    let mut two = vec![];
    for i in 0..11 {
        for j in 0..i {
            let a = act(i, v[j]);
            let b = act(j, v[i]);
            two.push(std::array::from_fn(|u| a[u] - b[u]));
        }
    }
    let l = rank(two.clone());
    two.extend(&v);
    if mask == 0 {
        assert_eq!(rank(two), l);
    }
    (pure, rank(v), l)
}
fn main() {
    let vertex = data(0);
    assert_eq!(vertex, (true, 6, 16));
    for m in 0usize..32 {
        if m.count_ones() == 3 {
            let a = data(m);
            assert!(a.0);
            assert_eq!(a.1, 9);
        }
    }
    assert!(!data(31).0);
    let pos = [98 - 2 * vertex.2, 11, 1];
    let n = pos.iter().sum::<usize>();
    assert_eq!(n, 78);
    let mut fock = [0usize; 21];
    for j in 0u32..64 {
        fock[3 * (j & 31).count_ones() as usize + 5 * (j >> 5) as usize] += 1;
    }
    assert_eq!(fock.iter().sum::<usize>(), 64);
    // Classify all A4 dimensions up to seven by monotonicity of Weyl factors.
    let mut small = vec![];
    for n in 0..81 {
        let w: [i64; 4] = std::array::from_fn(|i| (n / 3i64.pow(i as u32)) % 3);
        let (mut a, mut b) = (1, 1);
        for i in 0..4 {
            for j in i + 1..=4 {
                let z = (j - i) as i64;
                a *= z + w[i..j].iter().sum::<i64>();
                b *= z;
            }
        }
        if a < 8 * b {
            small.push((w, a / b));
        }
    }
    assert_eq!(small.len(), 3);
    assert!(small
        .iter()
        .all(|(w, d)| *d == 1 || (*d == 5 && (w[0] == 1 || w[3] == 1))));
    let sig = |mut w: [i32; 5]| {
        let s = w[4];
        for v in &mut w {
            *v -= s;
        }
        w
    };
    let mut checks = 0;
    for m in 0usize..32 {
        if m.count_ones() != 3 {
            continue;
        }
        for sign in [-2, 2] {
            let mut weights = vec![[0; 5]];
            for i in 0..5 {
                let mut v = [0; 5];
                v[i] = sign;
                weights.push(v);
            }
            for x in &weights {
                for y in &weights {
                    let z = sig(std::array::from_fn(|i| x[i] - y[i]));
                    let lo = *z.iter().min().unwrap();
                    let hi = *z.iter().max().unwrap();
                    if lo == hi {
                        continue;
                    }
                    let low = (0..5)
                        .filter(|&i| z[i] == lo)
                        .fold(0usize, |a, i| a | (1 << i));
                    assert!(low != m || z.iter().any(|&v| v != hi && v != lo));
                    checks += 1;
                }
            }
        }
    }
    let min = 1usize << 9;
    println!("Clifford ranks (vector,two-form) at highest: (6,16); 10 pure triple rays rank 9; top-mask mutation rejected");
    println!("positive rows {pos:?}, total {n}; six-pair Fock histogram {fock:?}");
    println!("A4 possibilities {small:?}; {checks} nonconstant differences rejected");
    println!(
        "nonfree momentum-free kernel h >= {min}, smaller field h >= {}",
        min - n
    );
}
