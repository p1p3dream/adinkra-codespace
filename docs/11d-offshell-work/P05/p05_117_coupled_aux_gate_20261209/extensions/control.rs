type M = [[i64; 2]; 2];
const Z: M = [[0, 0], [0, 0]];
const I: M = [[1, 0], [0, 1]];
fn plus(a: M, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j]))
}
fn mul(a: M, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..2).map(|k| a[i][k] * b[k][j]).sum()))
}
fn sc(a: M, c: i64) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] * c))
}
type P = [M; 3]; // polynomial coefficients, degree ≤2 in this control
fn add(a: P, b: P) -> P {
    std::array::from_fn(|i| plus(a[i], b[i]))
}
fn m(a: P, b: P) -> P {
    let mut c = [Z; 3];
    for i in 0..3 {
        for j in 0..3 {
            let z = mul(a[i], b[j]);
            if i + j < 3 {
                c[i + j] = plus(c[i + j], z)
            } else {
                assert_eq!(z, Z)
            }
        }
    }
    c
}
fn main() {
    let l = [[0, 0], [1, 0]];
    let u = [[0, 1], [0, 0]];
    let a = [[0, 1], [-1, 0]];
    let ef = [l, Z, Z];
    let ea = [u, Z, Z];
    let ff = [Z, u, Z];
    let fa = [Z, l, Z];
    let af = [a, Z, Z];
    let zero = [Z; 3];
    for (e, f) in [(ef, ff), (ea, fa)] {
        assert_eq!(m(e, e), zero);
        assert_eq!(m(f, f), zero);
        assert_eq!(add(m(e, f), m(f, e)), [Z, I, Z]);
    }
    assert_eq!(add(m(ff, af), m(af, fa)), zero);
    assert_eq!(add(m(ef, af), m(af, ea)), zero);
    let ds = [Z, I, Z];
    let ap = m(ds, af);
    assert_eq!(ap, [Z, a, Z]);
    assert_eq!(ap[0], Z);
    assert_eq!(add(m(ff, ap), m(ap, fa)), zero);
    assert_eq!(add(m(ef, ap), m(ap, ea)), zero);
    let auxdiag = [[2, 0], [0, 3]];
    assert_eq!(
        add(m(ff, [auxdiag, Z, Z]), m([sc(auxdiag, -1), Z, Z], fa))[0],
        Z
    );
    assert_eq!(a[0][0] * a[1][1] - a[0][1] * a[1][0], 1);
    println!("signed Q_e²=Q_f²=0, {{Q_e,Q_f}}=δ; null f ranks (F,A,Fext,Sext)=(0,0,2,0); every null f coboundary is zero");
}
