use std::{collections::BTreeMap, fs};
fn main() {
    let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
    let g = |a: usize, i: usize, j: usize| {
        let k = 72 + 2 * (1024 * a + 32 * i + j);
        i16::from_le_bytes([raw[k], raw[k + 1]]) as i64
    };
    let c = [0usize, 1, 2, 4, 8, 3, 5, 6];
    let h = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
    let act = |i: usize, m: usize| {
        let k = c.iter().position(|&j| i == j || 15 - i == j).unwrap();
        let b = 1 << k;
        let coef = match (c[k] == i, m & b == 0) {
            (true, true) => 1,
            (false, false) => 2 * h[i],
            _ => 0,
        };
        (
            m ^ b,
            if (m & (b - 1)).count_ones() % 2 == 0 {
                coef
            } else {
                -coef
            },
        )
    };
    let directions = [0, 2, 3, 4, 5, 7, 8, 9, 10];
    let mut operators = vec![];
    for (j, &a) in directions.iter().enumerate() {
        for &b in &directions[j + 1..] {
            let mut terms = vec![];
            for i in 0..16 {
                for u in 0..32 {
                    let z = (0..32)
                        .map(|k| g(a, u, k) * g(b, k, i) - g(b, u, k) * g(a, k, i))
                        .sum::<i64>();
                    if z != 0 {
                        assert!(u < 16);
                        terms.push((u, 15 - i, h[i] * z));
                    }
                }
            }
            operators.push((a, b, terms));
        }
    }
    assert_eq!(operators.len(), 36);
    let mut hist = BTreeMap::new();
    for x in 0usize..256 {
        if x.count_ones() % 2 != 0 {
            continue;
        }
        let mut eq = BTreeMap::new();
        let mut torus = [0; 4];
        let mut both = 0;
        for (n, (a, b, op)) in operators.iter().enumerate() {
            let mut y = [0i64; 256];
            for &(i, j, t) in op {
                let (k, d) = act(j, x);
                let (u, e) = act(i, k);
                y[u] += d * e * t;
            }
            if *a != 0 && *a + 5 == *b {
                torus[*a - 2] = y[x];
            }
            for (u, &v) in y.iter().enumerate() {
                if v != 0 && u != x {
                    eq.entry(u).or_insert([0i128; 36])[n] = v as i128;
                }
            }
        }
        assert!(torus.iter().all(|v| *v != 0));
        for i in 0..4 {
            for j in 0..i {
                if torus[i].abs() == torus[j].abs() {
                    both += 1;
                }
            }
        }
        let mut basis = BTreeMap::<usize, [i128; 36]>::new();
        for mut r in eq.values().copied() {
            for i in 0..36 {
                if r[i] == 0 {
                    continue;
                }
                if let Some(s) = basis.get(&i) {
                    let (u, v) = (r[i], s[i]);
                    for j in i..36 {
                        r[j] = r[j] * v - s[j] * u;
                    }
                } else {
                    basis.insert(i, r);
                    break;
                }
            }
        }
        *hist.entry(4 + 2 * both).or_insert(0) += 1;
        if x == 255 || x == 0 {
            println!(
                "mask={x} native torus={torus:?} projective tangent rank={}",
                basis.len()
            );
            assert_eq!(basis.len(), 13);
        }
        assert!(basis.len() >= 13);
    }
    assert_eq!(hist, BTreeMap::from([(10, 64), (16, 64)]));
    println!("native rank-four bounds={hist:?}");
}
