fn interp(mut y: Poly) -> Poly {
    let n = y.len();
    for k in 1..n {
        let a = inv(k as i64);
        for i in (k..n).rev() {
            y[i] = (y[i] - y[i - 1]) * a % P;
        }
    }
    for j in (0..n - 1).rev() {
        for i in j..n - 1 {
            y[i] = (y[i] - y[i + 1] * (j as i64)) % P;
        }
    }
    for x in &mut y {
        *x = x.rem_euclid(P);
    }
    trim(&mut y);
    y
}
