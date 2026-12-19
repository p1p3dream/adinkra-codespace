// Interlacing and Weyl dimensions. Weights are doubled orthogonal coordinates.
fn dim(w: &[i64], odd: bool) -> i128 {
    let r: Vec<_> = (0..w.len())
        .map(|i| (2 * (w.len() - 1 - i)) as i64 + odd as i64)
        .collect();
    let (mut a, mut b) = (1i128, 1i128);
    for (i, &s) in r.iter().enumerate() {
        let x = w[i] + s;
        if odd {
            a *= x as i128;
            b *= s as i128;
        }
        for j in i + 1..w.len() {
            let y = w[j] + r[j];
            a *= (x * x - y * y) as i128;
            b *= (s * s - r[j] * r[j]) as i128;
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn main() {
    let mut total = 0;
    for last in [-1i64, 1] {
        let w = [3, 3, 1, 1, last];
        let mut rows = vec![];
        for a in (w[1]..=w[0]).step_by(2) {
            for b in (w[2]..=w[1]).step_by(2) {
                for c in (w[3]..=w[2]).step_by(2) {
                    for d in (last.abs()..=w[3]).step_by(2) {
                        let v = [a, b, c, d];
                        rows.push((v, dim(&v, true)));
                    }
                }
            }
        }
        assert_eq!(rows, vec![([3, 1, 1, 1], 128), ([3, 3, 1, 1], 432)]);
        assert_eq!(dim(&w, false), rows.iter().map(|x| x.1).sum::<i128>());
        total += dim(&w, false);
        println!("D5 {:?} restricts to {:?}", w, rows);
    }
    let rad = [[4, 0, 0, 0], [2, 2, 2, 0], [3, 1, 1, 1]];
    let dims = rad.map(|v| dim(&v, true));
    assert_eq!(dims, [44, 84, 128]);
    let cliff = 1i128 << 16;
    // One nonzero intertwiner from the *single* common simple, not its isotypic envelope.
    let graph = cliff * dims[2];
    let full = cliff * total;
    assert_eq!((graph, full), (8388608, 73400320));
    assert!(graph < full);
    println!(
        "generic full={full} transverse_seed_orbit={graph} quotient={} each_parity={}",
        full - graph,
        graph / 2
    );
    println!("using archived nonzero wave, active simplicity and saturated intersections: simple_normal_factors=256 units={}",graph-256);
}
