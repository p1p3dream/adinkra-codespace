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
fn main() {
    let mut a = [[0; 8]; 2];
    for (c, (k, last)) in [(0, 0), (2, 1), (3, 1), (3, 0), (4, 1), (4, 0), (1, 1)]
        .into_iter()
        .enumerate()
    {
        for i in (0u32..2048).filter(|i| i.count_ones() == k && i >> 10 == last) {
            let metric = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            for (r, (x, y, z)) in [
                (0, (0, 0, 31)),
                (0, (0, 0, 31)),
                (1, (0, 31, 0)),
                (1, (31, 0, 0)),
            ] {
                let (out, u) = word(x, i);
                let (w, v) = word(z, i ^ 1024);
                if out == 0 {
                    a[r][c] += u * v * metric * pairing(y, w);
                }
            }
        }
    }
    for (r, i) in [0, 31].into_iter().enumerate() {
        let (w, s) = word(i, 1024);
        a[r][7] = 2 * s * pairing(0, w);
    }
    assert_eq!(
        a,
        [[-2, 0, 10, 0, 0, -20, 2, 0], [-1, 0, 5, 0, 0, -10, -1, -2]]
    );
    let contrast = |c: usize| a[0][c] - 2 * a[1][c];
    assert!((0..6).all(|c| contrast(c) == 0));
    assert_eq!((contrast(6), contrast(7)), (4, 4));
    assert_ne!(a[0][2] + 2 * a[1][2], 0);
    println!("independent two-row obstruction {a:?}, extra scalar and reversed sign detected");
}
