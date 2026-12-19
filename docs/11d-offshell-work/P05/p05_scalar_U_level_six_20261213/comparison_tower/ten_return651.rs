// Row order: V, 165, 330, 1. Check the unique relation against
// all diagonal two-mask equations and compute its ordered contraction.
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
    let mut fam = Vec::new();
    for i in 0..2048u32 {
        if let Some(j) = [1, 3, 4, 0].iter().position(|&d| d == i.count_ones()) {
            let e = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            fam.push((i, j, e));
        }
    }
    let z = [0, 1, -1, 15];
    let mut ctr = [0; 4];
    let mut n = 0;
    for s in 0..32u32 {
        for t in s..32 {
            let mut a = [[0i32; 4]; 32];
            for &(i, j, e) in &fam {
                for (p, q) in [(s, t), (t, s)] {
                    let (x, c) = word(p, i);
                    let (w, v) = word(x ^ s ^ t ^ 31, i);
                    a[x as usize][j] += e * c * v * pairing(q, w);
                }
                if s == 0 && t == 0 {
                    let (w, c) = word(0, i);
                    let (y, v) = word(w, i);
                    assert_eq!(y, 0);
                    ctr[j] += e * c * v;
                }
            }
            for r in a {
                assert_eq!((0..4).map(|j| r[j] * z[j]).sum::<i32>(), 0);
                n += 1;
            }
        }
    }
    let sum = (0..4).map(|j| ctr[j] * z[j]).sum::<i32>();
    println!("{n} ordered-mask support rows after symmetrization; kernel {z:?}; contraction {ctr:?} => {sum} / 60");
    assert_eq!(sum, -480);
    for j in 0..4 {
        let mut y = z;
        y[j] += 1;
        assert!([[-2, -10, 20, 2], [1, -9, 6, 1], [-1, 3, 18, 1]]
            .iter()
            .any(|r| (0..4).map(|i| r[i] * y[i]).sum::<i32>() != 0));
    }
    println!("four altered coefficients rejected");
}
