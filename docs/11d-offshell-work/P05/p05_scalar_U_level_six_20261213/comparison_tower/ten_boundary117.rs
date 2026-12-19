// Small representation and graph controls only. No field payload.
type W = [i64; 5];
fn dim(w: W) -> i128 {
    let rho = [8, 6, 4, 2, 0];
    let disc = |v: W| -> i128 {
        (0..5)
            .flat_map(|i| (i + 1..5).map(move |j| i128::from(v[i] * v[i] - v[j] * v[j])))
            .product()
    };
    let a = disc(std::array::from_fn(|i| rho[i] + w[i]));
    let b = disc(rho);
    assert!(a > 0 && a % b == 0);
    a / b
}
fn connected(e: &[[bool; 7]; 7]) -> bool {
    (1..127)
        .all(|s| (0..7).any(|i| (s >> i) & 1 == 1 && (0..7).any(|j| (s >> j) & 1 == 0 && e[i][j])))
}
fn main() {
    let w: [W; 7] = [
        [0; 5],
        [4, 0, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [1; 5],
        [1, 1, 1, 1, -1],
        [3, 1, 1, 1, 1],
        [3, 1, 1, 1, -1],
    ];
    let d = w.map(dim);
    assert_eq!(d, [1, 54, 120, 16, 16, 144, 144]);
    let mut e = [[false; 7]; 7];
    for i in 0..3 {
        let mut total = 0;
        for mask in 0..32 {
            let v: W = std::array::from_fn(|k| w[i][k] + 1 - 2 * ((mask >> k) & 1));
            if !(v.windows(2).all(|p| p[0] >= p[1]) && v[3] >= v[4].abs()) {
                continue;
            }
            total += dim(v);
            if let Some(j) = w.iter().position(|&x| x == v) {
                assert!(j >= 3);
                e[j][i] = true;
            }
        }
        assert_eq!(total, 32 * d[i]);
    }
    for j in 3..7 {
        assert_eq!([e[j][0], e[j][1], e[j][2]], [j < 5, j >= 5, true]);
        for i in 0..3 {
            e[i][3 + ((j - 3) ^ 1)] = e[j][i];
        }
    }
    assert!(connected(&e));
    println!("D5 {:?}, graph all 126 cuts crossed", d);
    for j in 3..5 {
        e[j][2] = false;
        e[2][j] = false;
    }
    assert!(!connected(&e));
    println!("without trace to 120 pair of edges: disconnected");
    let c = |n: i64, k: i64| (1..=k).fold(1, |a, i| a * (n + 1 - i) / i);
    for k in [2, 5] {
        assert_eq!(c(11, k), c(10, k) + c(10, k - 1));
        println!("{}={}+{}", c(11, k), c(10, k), c(10, k - 1));
    }
    assert_eq!(11 + c(11, 2) + c(11, 5), c(33, 2));
    // Support of [gamma_ij,gamma_I] in an orthogonal basis:
    // opposite ordering gives (-1)^(2 |I| - |{i,j} intersect I|).
    for degree in [1_u32, 5] {
        let mut hits = [0_u32; 2048];
        for blade in (0_u32..2048).filter(|x| x.count_ones() == degree) {
            for pair in (0_u32..2048).filter(|x| x.count_ones() == 2) {
                if (blade & pair).count_ones() == 1 {
                    hits[(blade ^ pair) as usize] += 1;
                }
            }
        }
        for (out, n) in hits.iter().enumerate() {
            let expected = if out.count_ones() == degree {
                degree * (11 - degree)
            } else {
                0
            };
            assert_eq!(*n, expected);
        }
        let count = hits.iter().filter(|&&n| n != 0).count();
        assert_eq!(count as i64, c(11, degree as i64));
        println!("rotation commutators cover degree {degree}: {count}");
    }
    assert_eq!(d.iter().sum::<i128>(), 583 - 88);
    assert_eq!(320 + 507 * 64, 32768);
    assert!(583 < 1 << 16);
    println!("495=583-88; 320+507*64=32768; 583 < 65536");
}
