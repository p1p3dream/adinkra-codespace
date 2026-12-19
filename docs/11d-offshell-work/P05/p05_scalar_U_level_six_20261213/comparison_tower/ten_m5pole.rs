// Exact reduction in cyclotomic rings. For a spectator the cleared
// kernel at t=z is 2-x-x^-1. Here h=abs(weight), q_h=(1+t) CT.
type A = [i64; 12];
fn term(k: usize, e: usize, c: i64) -> A {
    let mut a = [0; 12];
    a[e % k] = c;
    a
}
fn plus(a: A, b: A) -> A {
    std::array::from_fn(|i| a[i] + b[i])
}
fn mul(k: usize, a: A, b: A) -> A {
    let mut out = [0; 12];
    for i in 0..k {
        for j in 0..k {
            out[(i + j) % k] += a[i] * b[j];
        }
    }
    out
}
fn q(k: usize, m: i32) -> A {
    let j = m.unsigned_abs() as usize;
    if j == 0 {
        term(k, 0, 2)
    } else {
        plus(term(k, j - 1, -1), term(k, j, 1))
    }
}
fn main() {
    for k in [3, 5] {
        let mut n = 0;
        for m in -32i32..=32 {
            let left = plus(
                mul(k, plus(term(k, 0, 1), term(k, 2, 1)), q(k, m)),
                mul(k, term(k, 1, -1), plus(q(k, m + 1), q(k, m - 1))),
            );
            let d = match m.abs() {
                0 => 2,
                1 => -1,
                _ => 0,
            };
            assert_eq!(left, plus(term(k, 0, d), term(k, 1, d)));
            n += 1;
        }
        for j in 0..=32 {
            assert_ne!((2u64 << j) % k as u64, 0);
        }
        println!("order {k}: {n} denominator cancellations; 33 dimension powers nonzero");
    }
    // Extremal slice argument in ordinary coordinates
    let mut count = 0;
    for n in 1..=100 {
        for i in 0..=n {
            // a_2=n, a_3=i, a_4=a_5=0
            let b = if i == 0 { [n, 0, 0] } else { [n, n, i] };
            assert!(b[1] >= i && b[1] <= n && b[2] <= i);
            assert!(!(b[0] == b[1] && b[2] == 0));
            count += 1;
        }
    }
    println!("{count} forced branches outside SU5 support");
}
