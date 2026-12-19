// Check graded contragredient, Hilbert counts and top two rank layers.
// Matrices on one exterior mode, with the target parity suspended.
type Mat = [[i64; 2]; 2];
fn mul(x: Mat, y: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| x[i][0] * y[0][j] + x[i][1] * y[1][j]))
}
fn neg(x: Mat) -> Mat {
    x.map(|r| r.map(|a| -a))
}
fn tr(x: Mat) -> Mat {
    [[x[0][0], x[1][0]], [x[0][1], x[1][1]]]
}
fn dual(x: Mat, s: usize) -> Mat {
    let mut t = tr(x);
    for i in 0..2 {
        t[i][s] = -t[i][s];
    }
    t
}
fn main() {
    let mut bad = 0;
    for p in [-7, -1, 0, 1, 7] {
        let q = [[0, 1], [p, 0]];
        let d = [[0, 1], [-p, 0]];
        assert_eq!(mul(d, q), mul(neg(q), d));
        let qt = dual(q, 0);
        let final_q = dual(neg(q), 1);
        assert_eq!(mul(qt, qt), [[-p, 0], [0, -p]]);
        assert_eq!(mul(qt, tr(d)), mul(tr(d), final_q));
        if mul(tr(q), tr(q)) != mul(qt, qt) {
            bad += 1;
        }
    }
    assert_eq!(bad, 4);
    let mut s = [1i64; 6];
    for j in 1..6 {
        s[j] = s[j - 1] * (31 + j as i64) / j as i64;
    }
    let mut h = s;
    for j in 0..6 {
        if j >= 2 {
            h[j] -= 11 * s[j - 2];
        }
        if j >= 4 {
            h[j] += 66 * s[j - 4];
        }
        if j >= 5 {
            h[j] -= 32 * s[j - 5];
        }
    }
    assert_eq!(h[..4], [1, 32, 517, 5632]);
    let n = h[3] - h[2] + h[1] - h[0];
    let num = n << 32;
    assert_eq!(num, 22101901705216);
    let reduced = h[4] - n;
    assert!(reduced > 0);
    println!("Gamma through 5 {h:?}; generic rank each={num}, units={n}, opposite generic relation rank={reduced} regular units");
    println!(
        "opposite top {}, first layer {}; 4/4 ungraded transpose mutations caught away from zero",
        h[4],
        32 * h[4] - h[5]
    );
    let mut cases = 0;
    for m in [0, 1] {
        for n in [0, 1] {
            if n != 1 {
                continue;
            }
            let e = 2 - 2 * (m + n);
            if !(0..=1).contains(&e) {
                continue;
            }
            assert_eq!(m, 0);
            cases += 1;
        }
    }
    assert_eq!(cases, 1);
    let mut co = [0; 8];
    co[0] = 4;
    for j in 1..8 {
        co[j] = co[j - 1] * (8 - j) / j;
    }
    assert_eq!(co.iter().sum::<usize>(), 512);
    println!("opposite third syzygy charge homology by height 0..7 {co:?}");
}
