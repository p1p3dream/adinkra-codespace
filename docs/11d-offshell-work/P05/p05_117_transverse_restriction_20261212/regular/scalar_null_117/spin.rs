// Spin(9), doubled orthogonal coordinates. Active spin oscillator and radical labels.
use std::collections::BTreeMap as Map;
type W = [i32; 4];
type Ch = Map<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] - b[i])
}
fn put(c: &mut Ch, w: W, v: i64) {
    *c.entry(w).or_default() += v;
}
fn size(c: &Ch) -> i64 {
    c.values().sum()
}
fn exterior(xs: &[W], d: usize) -> Ch {
    let mut g = vec![Ch::new(); d + 1];
    put(&mut g[0], [0; 4], 1);
    for &x in xs {
        for j in (1..=d).rev() {
            for (u, m) in g[j - 1].clone() {
                put(&mut g[j], add(x, u), m);
            }
        }
    }
    g.pop().unwrap()
}
fn hw(mut c: Ch) -> Ch {
    for i in 0..4 {
        for j in i..4 {
            for s in if i == j { vec![0] } else { vec![-2, 2] } {
                let mut a = [0; 4];
                a[i] = -2;
                a[j] += s;
                for (w, m) in c.clone() {
                    put(&mut c, add(w, a), -m);
                }
                c.retain(|_, m| *m != 0);
            }
        }
    }
    c.retain(|w, _| w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= 0);
    c
}
fn inv(x: &Ch, y: &Ch) -> i64 {
    // Direct B4 alternant for multiplicity of the trivial in x times y.
    let r = [7, 5, 3, 1];
    let mut z = 0;
    for mut n in 0..24 {
        let mut v = r;
        let mut s = 1;
        for i in 0..4 {
            let j = i + n % (4 - i);
            n /= 4 - i;
            v.swap(i, j);
            if i != j {
                s = -s;
            }
        }
        for mask in 0u32..16 {
            let a = sub(
                r,
                std::array::from_fn(|i| v[i] * (1 - 2 * ((mask >> i & 1) as i32))),
            );
            for (&w, &m) in x {
                z += s * (-1i64).pow(mask.count_ones()) * m * y.get(&sub(a, w)).unwrap_or(&0);
            }
        }
    }
    z
}
fn main() {
    let l: Vec<W> = (0..16)
        .map(|i| std::array::from_fn(|j| 1 - 2 * (i >> j & 1)))
        .collect();
    let mut spin = Ch::new();
    for mask in 0..256 {
        let mut w = [0; 4];
        for i in 0..8 {
            if mask >> i & 1 == 0 {
                w = add(w, l[2 * i]);
            } else {
                w = sub(w, l[2 * i]);
            }
        }
        assert!(w.iter().all(|a| a % 2 == 0));
        put(&mut spin, w.map(|a| a / 2), 1);
    }
    let s = hw(spin.clone());
    assert_eq!(size(&spin), 256);
    assert_eq!(
        s,
        Ch::from([([4, 0, 0, 0], 1), ([2, 2, 2, 0], 1), ([3, 1, 1, 1], 1)])
    );
    let mut mult = vec![];
    for d in 0..=3 {
        let c = exterior(&l, d);
        let a = hw(c.clone());
        let n = inv(&spin, &c);
        assert_eq!(
            n,
            a.iter()
                .map(|(w, m)| s.get(w).unwrap_or(&0) * m)
                .sum::<i64>()
        );
        println!(
            "exterior {d}: dim {}, highest {a:?}, active matches {n}",
            size(&c)
        );
        mult.push(n);
    }
    let [a, b, c, e]: [i64; 4] = mult.try_into().unwrap();
    let layers = [a, b, c - a, e - b, e - c];
    assert_eq!(layers, [0, 0, 1, 1, 0]);
    assert_eq!(layers.iter().sum::<i64>(), 2 * e);
    assert_eq!(e, 1);
    println!("physical types by layer {layers:?}; socle multiplicity {}; uncorrected exterior-three substitute would give {e}",e-c);
    println!(
        "socle dimension {}, quotient dimension {}",
        440 * 65536,
        1120 * 65536
    );
}
