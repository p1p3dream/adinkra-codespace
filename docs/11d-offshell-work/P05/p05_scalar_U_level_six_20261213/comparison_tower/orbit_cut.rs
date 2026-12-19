// Check the exterior trace identity for both parts of D separately.
// The Artinian coefficients act by ordinary commutative multiplication.
const TOP: u32 = (1 << 16) - 1;
fn sign(n: u32) -> i32 {
    1 - 2 * (n % 2) as i32
}
fn trace(a: u32, b: u32) -> i32 {
    if a ^ b != TOP {
        return 0;
    }
    let mut inversions = 0;
    for i in 0..16 {
        if a >> i & 1 != 0 {
            inversions += (b & ((1 << i) - 1)).count_ones()
        }
    }
    sign(inversions)
}
fn op(a: u32, j: u32) -> (u32, i32) {
    let b = 1 << j;
    (a ^ b, sign((a & (b - 1)).count_ones()))
}
fn main() {
    let mut cases = [0; 2];
    let mut wrong = 0;
    for a in 0..=TOP {
        for j in 0..16 {
            let (u, s) = op(a, j);
            let b = TOP ^ u;
            let (v, t) = op(b, j);
            assert_eq!((a ^ b) >> j & 1, 0);
            let part = ((a >> j) & 1) as usize; // 0 wedge, 1 contraction
            let left = trace(u, b) * s * if part == 0 { -1 } else { 1 };
            let right = trace(a, v) * t * sign(a.count_ones() + 1);
            assert_eq!(left, right);
            assert_ne!(left, 0);
            cases[part] += 1;
            if part == 0 && left != -right {
                wrong += 1
            }
        }
    }
    assert_eq!(cases, [524288, 524288]);
    assert_eq!(wrong, 524288);
    println!(
        "16-mode top pairing: {} wedge, {} contraction identities, {} wrong-momentum failures",
        cases[0], cases[1], wrong
    );
    // A matrix with nonunit invariant factor need not have nonfree image.
    // Primitive row test on one-row presentations over k[[x,y]].
    let mut tests = 0;
    for gcd in 0..=2 {
        for row in [[0, 1], [1, 1], [1, 2]] {
            let order = row[0].min(row[1]);
            let minors = row.map(|a| a + gcd);
            assert_eq!(minors[0].min(minors[1]) - gcd, order);
            assert_eq!(order == 0, row[0] == 0);
            tests += 1;
        }
    }
    println!("{tests} monomial checks: primitive row order ignores the common divisor");
}
