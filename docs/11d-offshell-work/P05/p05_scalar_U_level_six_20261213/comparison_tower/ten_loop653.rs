// Independent two-row calculation: parity action on a monomial, not matrices.
// Mask i encodes occupied positions. Ordered words use decreasing operators
// (first applied is the least index).
fn word(mut x: u32, i: u32) -> (u32, i32) {
    let mut a = 1;
    for j in 0..11 {
        if i >> j & 1 == 0 {
            continue;
        }
        let b = 1 << (j % 5);
        if j == 10 {
            if x.count_ones() % 2 == 1 {
                a = -a;
            }
            continue;
        }
        if (x & (b - 1)).count_ones() % 2 == 1 {
            a = -a;
        }
        if j >= 5 && x & b != 0 {
            a = -a;
        }
        x ^= b;
    }
    (x, a)
}
fn pairing(t: u32, y: u32) -> i32 {
    if t ^ y != 31 {
        return 0;
    }
    let k = t.count_ones();
    let crossings = (0..5)
        .filter(|j| t >> j & 1 != 0)
        .map(|j| (y & ((1 << j) - 1)).count_ones())
        .sum::<u32>();
    if (k * (k + 1) / 2 + crossings) % 2 == 0 {
        1
    } else {
        -1
    }
}
// Three vertex equations for S -> alternating form -> S.
fn main() {
    let mut a = [[0i64; 4]; 3];
    for (r, (t, u)) in [(0u32, 0u32), (7, 0), (15, 0)].into_iter().enumerate() {
        for i in 0..2048u32 {
            let Some(j) = [1, 3, 4, 2].iter().position(|&d| d == i.count_ones()) else {
                continue;
            };
            let eps = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            for (p, q) in [(0, t), (t, 0)] {
                let (x, c) = word(p, i);
                if x != u {
                    continue;
                }
                let (w, v) = word(x ^ 31 ^ t, i);
                a[r][j] += (eps * c * v * pairing(q, w)) as i64;
            }
        }
    }
    let [x, y, z] = a;
    let det = |k: usize| {
        x[0] * (y[1] * z[k] - y[k] * z[1]) - x[1] * (y[0] * z[k] - y[k] * z[0])
            + x[k] * (y[0] * z[1] - y[1] * z[0])
    };
    println!("V,165,330,extra 55 {a:?}; determinant {}", det(2));
    assert_eq!(det(2), 480);
    assert_eq!(det(3), -160);
    let h = [2i64, 1, 1];
    for i in 0..3 {
        let [v, u, w, d] = a[i];
        assert_eq!(u - w + 15 * h[i], 0);
        assert_eq!(15 * v + 2 * u + w + 3 * d, 0);
    }
    println!("scalar and 55 controls: R3=L/15+2H/3, R4=-L/15+H/3, RV=5H");
}
