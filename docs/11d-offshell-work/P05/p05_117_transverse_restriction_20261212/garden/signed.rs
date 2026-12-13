// Four graded tensor factors of the real 8-generator octonion model.
// Local bit 3 is parity, local bits 0..2 are the octonion basis index.
fn left(a: usize, x: usize) -> (usize, i8) {
    if a == 0 {
        return (x, 1);
    }
    if x == 0 {
        return (a, 1);
    }
    if a == x {
        return (0, -1);
    }
    for (b, c, d) in [
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    ] {
        for (u, v, w) in [(b, c, d), (c, d, b), (d, b, c)] {
            if (a, x) == (u, v) {
                return (w, 1);
            }
            if (a, x) == (v, u) {
                return (w, -1);
            }
        }
    }
    unreachable!()
}
fn step(i: usize, s: usize) -> (usize, i8) {
    let shift = 4 * (i / 8);
    let a = i % 8;
    let x = (s >> shift) & 15;
    let (y, mut sign) = left(a, x & 7);
    // Rephase the seventh imaginary basis vector at both ends for affine signs.
    if (x & 7 == 7) != (y == 7) {
        sign = -sign;
    }
    // odd to even is L, even to odd uses transpose, i.e. left conjugate.
    if x < 8 && a != 0 {
        sign = -sign
    }
    if (s & ((1 << shift) - 1) & 0x8888).count_ones() % 2 == 1 {
        sign = -sign
    }
    (s ^ (x << shift) ^ ((y | ((x ^ 8) & 8)) << shift), sign)
}
fn main() {
    let mut q = Vec::new();
    for i in 0..32 {
        let col: Vec<_> = (0..65536).map(|x| step(i, x)).collect();
        for (x, &(y, s)) in col.iter().enumerate() {
            assert_eq!(col[y], (x, s));
            assert_eq!(((x ^ y) & 0x8888).count_ones(), 1);
        }
        q.push(col);
    }
    let mut n = [0u64; 2];
    for x in 0usize..65536 {
        let p = ((x & 0x8888).count_ones() & 1) as usize;
        for i in 0..32 {
            for j in i..32 {
                let (y, a) = q[i][x];
                let (z, b) = q[j][x];
                let (v, c) = q[j][y];
                let (w, d) = q[i][z];
                assert_eq!(v, w);
                if i == j {
                    assert_eq!(v, x);
                    assert_eq!(a * c + b * d, 2)
                } else {
                    assert_eq!(a * c + b * d, 0)
                }
                n[p] += 1;
            }
        }
    }
    assert_eq!(n, [17301504; 2]);
    eprintln!("real signed generic model: L/R identities checked on even and odd columns: {:?}; no native physical rows",n);
    for (i, col) in q.iter().enumerate() {
        let f = col[0].0;
        let b = col[0].1;
        let mut mask = 0usize;
        for j in 0..16 {
            if col[1 << j].1 != b {
                mask |= 1 << j;
            }
        }
        for (s, &(dest, sign)) in col.iter().enumerate() {
            assert_eq!(
                (dest, sign),
                (
                    s ^ f,
                    if (s & mask).count_ones() % 2 == 0 {
                        b
                    } else {
                        -b
                    }
                )
            );
        }
        println!("{} {} {} {}", i, f, mask, b);
    }
}
