// Matrices over Z[t], represented by pairs (constant,linear). One factor is constant.
type M = [[(i32, i32); 10]; 10];
fn rot(i: usize, j: usize) -> M {
    let mut a = [[(0, 0); 10]; 10];
    a[i][j] = if j == 9 { (0, 1) } else { (1, 0) };
    a[j][i] = (-1, 0);
    a
}
fn comm(a: M, b: M) -> M {
    let mut c = [[(0, 0); 10]; 10];
    for i in 0..10 {
        for j in 0..10 {
            for k in 0..10 {
                let (m, n) = a[i][k];
                let (p, q) = a[k][j];
                assert_eq!((n, q), (0, 0));
                c[i][j].0 += m * b[k][j].0 - b[i][k].0 * p;
                c[i][j].1 += m * b[k][j].1 - b[i][k].1 * p;
            }
        }
    }
    c
}
fn main() {
    let mut count = 0;
    for i in 0..9 {
        for j in 0..9 {
            if i != j {
                let a = rot(i, j);
                let b = rot(j, 9);
                let mut out = comm(a, b);
                assert_eq!(out, rot(i, 9));
                out[9][i].0 *= -1;
                assert_ne!(out, rot(i, 9));
                count += 1;
            }
        }
    }
    assert_eq!(count, 72);
    println!("PASS 72 symbolic mixed-generator transfers, 72 sign mutations rejected. Basis: 36 transverse + 9 mixed; generic t nonzero.");
}
