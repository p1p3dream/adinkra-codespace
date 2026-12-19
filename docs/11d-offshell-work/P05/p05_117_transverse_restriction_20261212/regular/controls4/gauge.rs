// Complexified 4D superspace. All spinor slots independent after complexification.
type V = [i128; 16];
type P = [[i128; 2]; 2];
fn base(i: usize) -> V {
    let mut v = [0; 16];
    v[i] = 1;
    v
}
fn plus(a: V, b: V, n: i128) -> V {
    std::array::from_fn(|i| a[i] + n * b[i])
}
fn pairing(p: P, i: usize, j: usize) -> i128 {
    match (i < 2, j < 2) {
        (true, false) => p[i][j - 2],
        (false, true) => p[j][i - 2],
        _ => 0,
    }
}
fn op(p: P, i: usize, sign: i128, v: V) -> V {
    let mut w = [0; 16];
    for (mask, c) in v.into_iter().enumerate() {
        for j in 0..4 {
            let k = 1 << j;
            let a = if mask & k != 0 {
                (i == j) as i128
            } else {
                sign * pairing(p, i, j)
            };
            w[mask ^ k] += c * a * (-1i128).pow((mask & (k - 1)).count_ones());
        }
    }
    w
}
fn chir(p: P, i: usize, v: V) -> V {
    op(p, i, -1, op(p, i + 1, -1, v))
}
fn old(p: P, l: [V; 4]) -> [V; 6] {
    let d = |i, x| op(p, i, -1, x);
    let mut w = [[0; 16]; 6];
    for i in 0..2 {
        for j in 0..2 {
            w[i * 2 + j] = plus(d(j + 2, l[i]), d(i, l[j + 2]), -1);
        }
    }
    w[4] = chir(p, 2, plus(d(1, l[0]), d(0, l[1]), -1));
    w[5] = chir(p, 0, plus(d(3, l[2]), d(2, l[3]), -1));
    w
}
fn rank(v: Vec<Vec<i128>>) -> usize {
    let mut piv = std::collections::BTreeMap::<usize, Vec<i128>>::new();
    for mut a in v {
        while let Some(j) = a.iter().position(|x| *x != 0) {
            if let Some(row) = piv.get(&j) {
                let x = a[j];
                let mut g = 0;
                for (y, z) in a.iter_mut().zip(row) {
                    *y = *y * row[j] - x * z;
                    let mut h = y.abs();
                    while h != 0 {
                        (g, h) = (h, g % h)
                    }
                }
                if g != 0 {
                    for x in &mut a {
                        *x /= g;
                    }
                }
            } else {
                piv.insert(j, a);
                break;
            }
        }
    }
    piv.len()
}
fn pair(v: &[Vec<i128>]) -> [usize; 2] {
    std::array::from_fn(|k| {
        rank(
            v.iter()
                .map(|w| {
                    w.iter()
                        .enumerate()
                        .filter(|(i, _)| (i % 16).count_ones() % 2 == k as u32)
                        .map(|(_, x)| *x)
                        .collect()
                })
                .collect(),
        )
    })
}
fn main() {
    for p in [
        [[0, 0], [0, 0]],
        [[1, 0], [0, 0]],
        [[1, 0], [0, 1]],
        [[2, -3], [1, 4]],
        [[1, 2], [-2, -4]],
    ] {
        let zero = p == [[0, 0], [0, 0]];
        let mut vector = vec![];
        let mut sg = vec![];
        let mut chi = vec![];
        let mut mutations = 0;
        for k in 0..16 {
            let v = base(k);
            let q = |i, x| op(p, i, 1, x);
            let d = |i, x| op(p, i, -1, x);
            for i in 0..4 {
                for j in 0..4 {
                    assert_eq!(
                        plus(q(i, q(j, v)), q(j, q(i, v)), 1),
                        v.map(|x| 2 * pairing(p, i, j) * x)
                    );
                    assert_eq!(
                        plus(d(i, d(j, v)), d(j, d(i, v)), 1),
                        v.map(|x| -2 * pairing(p, i, j) * x)
                    );
                    assert_eq!(plus(q(i, d(j, v)), d(j, q(i, v)), 1), [0; 16]);
                }
                for m in [0, 2] {
                    assert_eq!(chir(p, m, q(i, v)), q(i, chir(p, m, v)));
                }
            }
            for m in [0, 2] {
                let x = chir(p, m, v);
                assert_eq!(d(m, x), [0; 16]);
                assert_eq!(d(m + 1, x), [0; 16]);
                vector.push(x.to_vec());
            }
            if k & 12 == 12 {
                let c = chir(p, 2, v);
                assert_eq!(c[k ^ 12].abs(), 1);
                chi.push(c.to_vec());
            }
            for a in 0..4 {
                let mut l = [[0; 16]; 4];
                l[a] = v;
                let w = old(p, l);
                for j in 0..4 {
                    assert_eq!(d(j, w[if j >= 2 { 4 } else { 5 }]), [0; 16]);
                }
                for i in 0..4 {
                    let x = old(p, l.map(|z| q(i, z)));
                    let y = w.map(|z| q(i, z));
                    assert_eq!(x, y.map(|z| z.map(|t| -t)));
                    if x != y {
                        mutations += 1;
                    }
                }
                sg.push(w.into_iter().flatten().collect::<Vec<_>>());
            }
        }
        let c = pair(&chi);
        let u = pair(&vector);
        let g = pair(&sg);
        assert_eq!(c, [2, 2]);
        assert_eq!(u, if zero { [3, 4] } else { [4, 4] });
        assert_eq!(g, if zero { [20, 20] } else { [24, 24] });
        assert!(mutations > 0);
        println!("p={p:?} chiral={c:?} vector rank={u:?} quotient={:?}; old-minimal rank={g:?} quotient={:?}; wrong-sign detections={mutations}",u.map(|x|8-x),g.map(|x|36-x));
    }
    // Allowed proper kernel sizes of a real scalar under the charge and zero-symbol tests.
    for d in [4, 8, 12] {
        let odd_ok = d / 2 % 4 == 0;
        let even_ok = (1..=3).any(|a| a == d / 2 || a + 4 == d / 2);
        assert!(!(odd_ok && even_ok));
        println!("kernel {d}: odd reality {odd_ok}, even with socle {even_ok}");
    }
}
