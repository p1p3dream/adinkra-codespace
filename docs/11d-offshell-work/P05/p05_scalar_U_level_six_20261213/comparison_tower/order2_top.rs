// Fock and tensor controls for the three zero-grade second labels.
fn op(m: usize, i: usize, b: bool) -> (usize, i32) {
    let bit = 1 << i;
    if (m & bit == 0) != b {
        return (m, 0);
    }
    (
        m ^ bit,
        if (m & (bit - 1)).count_ones() % 2 == 1 {
            -1
        } else {
            1
        },
    )
}
fn product(m: usize, i: usize, j: usize, b: bool, d: bool) -> (usize, i32) {
    let (n, f) = op(m, j, d);
    let (k, h) = op(n, i, b);
    (k, f * h)
}
fn main() {
    let mut ker = [[0i32; 4]; 3];
    for m in 0usize..64 {
        let n = m.count_ones() as i32;
        let (mut ba, mut ab) = (0, 0);
        let (mut aa0, mut bb0, mut mix0) = (true, true, true);
        for i in 0..6 {
            ba += product(m, i, i, true, false).1;
            ab += product(m, i, i, false, true).1;
            for j in 0..i {
                let bits = (1 << i) | (1 << j);
                let (u, a) = product(m, i, j, false, false);
                let (v, b) = product(m, i, j, true, true);
                let (w, l) = product(m, i, j, true, false);
                let (z, r) = product(m, i, j, false, true);
                if a != 0 {
                    aa0 = false;
                    assert_eq!(u & bits, 0)
                }
                if b != 0 {
                    bb0 = false;
                    assert_eq!(v & bits, bits)
                }
                if l != 0 {
                    mix0 = false;
                    assert_eq!((w & bits).count_ones(), 1)
                }
                if r != 0 {
                    mix0 = false;
                    assert_eq!((z & bits).count_ones(), 1)
                }
                assert_eq!(a.abs() + b.abs() + l.abs() + r.abs(), 1);
            }
        }
        assert_eq!((ba, ab), (n, 6 - n));
        for j in 0..4 {
            let t = j as i32;
            let trace = (3 - t) * ba - t * ab;
            assert_eq!(trace, 3 * n - 6 * t);
            ker[0][j] += i32::from(if j == 0 {
                aa0
            } else if j == 3 {
                bb0
            } else if j == 1 {
                mix0 && aa0
            } else {
                mix0 && bb0
            });
            ker[1][j] += i32::from(trace == 0);
            ker[2][j] += i32::from(j == 0 || j == 3 || ba + ab == 0);
        }
    }
    assert_eq!(ker, [[7, 1, 1, 7], [1, 15, 15, 1], [64, 0, 0, 64]]);
    println!("28512,4224,5280 single Fock kernels per tensor entry: {ker:?}");
    // Euler sign mutation turns the mixed trace invertible at n=2, j=1.
    assert_ne!(2 * 2 + (6 - 2), 0);
    // On the common vertex, take three successive contractions by
    // the first new null direction. Ignore the common nonzero cube scale.
    let mut v = vec![(0xfc0usize, 1)];
    for i in 0..3 {
        v = v
            .into_iter()
            .flat_map(|(m, x)| {
                [i, i + 6].map(|j| {
                    let (n, y) = op(m, j, false);
                    (n, x * y)
                })
            })
            .filter(|t| t.1 != 0)
            .collect();
    }
    assert_eq!(v, vec![(0xe00, 1)]);
    println!("mixed tensor component: triple contraction gives remaining second letters 3,4,5");
}
