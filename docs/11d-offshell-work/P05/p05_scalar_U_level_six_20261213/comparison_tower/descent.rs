// Test Q_x Q_top on the odd-coordinate lift, before and after a sign mutation.
// The parity vector gives a symmetric antidiagonal bilinear.
#[allow(dead_code)]
mod g {
    include!("pure.rs");
    pub fn b(i: usize, j: usize) -> i128 {
        let mut e = [0; 32];
        let mut f = e;
        e[i] = 1;
        f[j] = 1;
        pairing(e, act(10, f))
    }
}
fn main() {
    let mut n = 0;
    for i in 0..32 {
        for j in 0..32 {
            let b = g::b(i, j);
            assert_eq!(b, g::b(j, i));
            assert_eq!(b != 0, i + j == 31);
            // v'_j has lambda_i coefficient; d v' equals d v by alternation.
            let corr =
                |i: usize, j: usize| (i == 0) as i128 * g::b(0, j) - (j == 0) as i128 * g::b(i, 0);
            assert_eq!(corr(i, j), -corr(j, i));
            if j == 0 {
                assert_eq!(b + corr(i, j), 0);
                n += (b - corr(i, j) != 0) as i32;
            }
        }
    }
    assert_eq!(n, 1);
    let a = g::b(0, 31);
    // theta_0 theta_31 ordered, contraction in 31 then 0.
    let witness = -(a + a);
    assert_eq!(witness.abs(), 2);
    assert_eq!(-(a - a), 0);
    println!("1024 symmetric entries and correction signs; Qx v'=0; opposite correction fails at {n} coefficient; beta(x,top)={a}, detector={witness}, mutation=0");
}
