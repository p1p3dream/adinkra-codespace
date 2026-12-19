const Q: [i64; 9] = [1, -2, 2, -2, 2, -2, 2, -2, 2];
fn ev(a: [i64; 9]) -> i64 {
    let t = Q[0] * a[0] * a[0] - Q[1] * a[1] * a[1];
    t * t
}
fn mean99(q: [i64; 9], ev: fn([i64; 9]) -> i64) -> i64 {
    let mut z = 0;
    for i in 0..9 {
        let mut x = [0; 9];
        x[i] = 1;
        let a = ev(x);
        assert_eq!(12 % (q[i] * q[i]), 0);
        z += 12 / (q[i] * q[i]) * a;
        for j in (i + 1)..9 {
            let mut y = [0; 9];
            y[j] = 1;
            let b = ev(y);
            x[j] = 1;
            let p = ev(x);
            x[j] = -1;
            let m = ev(x);
            x[j] = 0;
            let c = (p + m - 2 * a - 2 * b) / 2;
            assert_eq!(4 % (q[i] * q[j]), 0);
            z += 4 / (q[i] * q[j]) * c;
        }
    }
    z
}
fn main() {
    let mut count = 0;
    for k in 0..=3i64 {
        let (d, u) = (3 + k, 3 - k);
        for a in 0..=4i64 {
            if a > d || 4 - a > u {
                continue;
            }
            let (x, y) = (d - a, u - (4 - a));
            assert_eq!(x + y, 2);
            let splits = (x + 1) * (y + 1);
            println!(
                "k={k} d={d} u={u} left_down={a} spectator=({x},{y}) theta_lambda_splits={splits}"
            );
            count += splits;
        }
    }
    assert_eq!(count, 30);
    let m = mean99(Q, ev);
    let wrong = mean99(Q.map(i64::abs), ev);
    assert_eq!(m, 16);
    assert_ne!(wrong, m);
    println!("surviving degree/pricing classes={count}; planted STF×STF sphere mean {m}/99; abs-metric mutation {wrong}/99");
}
