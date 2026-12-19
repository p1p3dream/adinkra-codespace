// B5. Dots in doubled orthogonal coordinates. All displayed Casimirs multiplied by four.
type W = [i128; 5];
fn data(w: W) -> (i128, i128) {
    let rho = [9, 7, 5, 3, 1];
    let mut n = 1;
    let mut d = 1;
    let mut c = 0;
    for i in 0..5 {
        let x = rho[i] + w[i];
        c += w[i] * (2 * rho[i] + w[i]);
        n *= x;
        d *= rho[i];
        for j in i + 1..5 {
            n *= x * x - (rho[j] + w[j]) * (rho[j] + w[j]);
            d *= rho[i] * rho[i] - rho[j] * rho[j];
        }
    }
    assert_eq!(n % d, 0);
    (n / d, c)
}
fn main() {
    let (s, a) = data([1; 5]);
    let (u, b) = data([2, 2, 0, 0, 0]);
    let (v, c) = data([2; 5]);
    assert_eq!((s, u, v), (32, 55, 462));
    assert_eq!(u + v, 517);
    let mut adj = vec![];
    for t in [[3, 3, 1, 1, 1], [3; 5]] {
        let (r, z) = data(t);
        let h = z + 3 * a - 3 * b;
        let m = 3 * (c - b);
        assert!(h > 0 && h <= m);
        assert_eq!(12 * h % m, 0);
        let w = 12 * h / m;
        assert_eq!(3 * ((12 - w) * b + w * c), 12 * (z + 3 * a));
        for bad in [12 - w, 0, w + 1] {
            assert_ne!(3 * ((12 - bad) * b + bad * c), 12 * (z + 3 * a));
        }
        println!("dim={r} 4C={z} 55 weight={}/12 462 weight={w}/12", 12 - w);
        adj.push((r, 12 - w, w));
    }
    assert_eq!(adj, vec![(1408, 5, 7), (4224, 0, 12)]);
    let unit = 1i128 << 32;
    let k = 486 * unit + 1728 * 65536;
    assert_eq!(k - (486 * unit + 495), 1728 * 65536 - 495);
    println!(
        "K at multiplicity 1728: {k}; injection {}; excess {}",
        486 * unit + 495,
        k - 486 * unit - 495
    );
    for (d, _, _) in adj {
        assert!(k < d * unit);
        println!("free cover of {d} alone requires r >= {}", (d - 486) * unit);
    }
}
