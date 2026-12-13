// Complement metric on the two exterior oscillators. Phase i^n, exact mod 4.
fn sign(b: bool) -> i32 {
    if b {
        2
    } else {
        0
    }
}
fn c(x: u16) -> i32 {
    // top coefficient of rev(x) wedge !x; reversal cancels the triangular sign.
    sign((x & 0xaa).count_ones() % 2 == 1)
}
fn parity(x: u16) -> i32 {
    (x.count_ones() % 2) as i32
}
fn scalar(x: u16, s: i32) -> i32 {
    let a = parity(x & 255);
    let b = parity(x >> 8);
    a - b + 2 * a * b + 2 * s * (a + b)
}
fn metric(x: u16, s: i32) -> i32 {
    scalar(x, s) + c(x & 255) + c(x >> 8)
}
fn action(x: u16, i: usize) -> Option<(u16, i32)> {
    let bit = 1u16 << (i / 2);
    let insert = i % 2 == 0;
    if (x & bit == 0) != insert {
        return None;
    }
    Some((x ^ bit, sign(parity(x & (bit - 1)) != 0)))
}
fn main() {
    let mut pass = [0; 2];
    let mut flipped = [0; 2];
    let mut cross = [0; 2];
    for s in 0..2 {
        for x in 0..=u16::MAX {
            assert_eq!((metric(x, s) - metric(!x, s)).rem_euclid(4), 0);
            for i in 0..32 {
                let Some((u, l)) = action(x, i) else { continue };
                let y = !u;
                let (v, r) = action(y, i).unwrap();
                assert_eq!(v, !x);
                let group = i / 16;
                let lhs = metric(u, s) + l;
                let rhs = metric(x, s) + r + 1 + 2 * (s + parity(x)) + 2 * (group as i32);
                assert_eq!((lhs - rhs).rem_euclid(4), 0);
                pass[group] += 1;
                if (lhs - rhs - 2).rem_euclid(4) != 0 {
                    flipped[group] += 1;
                }
                if (lhs - rhs - 2 * parity(u & 255) * parity(u >> 8)
                    + 2 * parity(x & 255) * parity(x >> 8))
                .rem_euclid(4)
                    != 0
                {
                    cross[group] += 1;
                }
            }
        }
    }
    assert_eq!(pass, [1048576; 2]);
    assert_eq!(pass, flipped);
    assert_eq!(cross, [524288; 2]);
    println!("32 Ward labels, both overall gradings: supported {pass:?}, sign mutations {flipped:?}, missing cross sign {cross:?}");
    for even in [0, 1] {
        let mut total = 0;
        for x in 0..256u16 {
            if parity(x) != even {
                continue;
            }
            let y = 255 - x;
            assert_eq!((c(x) + c(y)) % 4, 0);
            total += 1;
        }
        assert_eq!(total, 128);
        println!("reference X mask parity {even}: coevaluation with dual metric = {total}");
    }
}
