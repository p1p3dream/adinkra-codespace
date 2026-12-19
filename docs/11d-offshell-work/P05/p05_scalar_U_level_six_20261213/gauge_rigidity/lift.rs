// Two radical generators q^2=r^2=0, rq=t-qr, at first infinitesimal order.
// Basis 1,q,r,qr. Exhaustion of the leading and first order columns is over Q.
type V = [i64; 4];
type J = [V; 2];
fn q(x: J) -> J {
    x.map(|u| [0, u[0], 0, u[2]])
}
fn r(x: J) -> J {
    let mut z = x.map(|u| [0, 0, u[0], -u[1]]);
    z[1][0] += x[0][1];
    z[1][2] += x[0][3];
    z
}
fn t(x: J) -> J {
    [[0; 4], x[0]]
}
fn combine(a: J, b: J, scale: i64) -> J {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + scale * b[i][j]))
}
fn base(i: usize) -> J {
    let mut z = [[0; 4]; 2];
    z[i / 4][i % 4] = 1;
    z
}
fn mul(i: usize, z: J) -> J {
    match i % 4 {
        0 => z,
        1 => q(z),
        2 => r(z),
        _ => q(r(z)),
    }
}
fn rank(mut a: Vec<Vec<i64>>) -> usize {
    let mut i = 0;
    for k in 0..a[0].len() {
        if let Some(j) = (i..a.len()).find(|&j| a[j][k] != 0) {
            a.swap(i, j);
            for j in i + 1..a.len() {
                let v = a[j][k];
                if v == 0 {
                    continue;
                }
                assert_eq!(a[i][k].abs(), 1);
                for l in k..a[j].len() {
                    a[j][l] -= v * a[i][k] * a[i][l];
                }
            }
            i += 1;
        }
    }
    i
}
fn flat(x: J) -> Vec<i64> {
    x.into_iter().flatten().collect()
}
fn main() {
    for i in 0..8 {
        let x = base(i);
        assert_eq!(q(q(x)), [[0; 4]; 2]);
        assert_eq!(r(r(x)), [[0; 4]; 2]);
        assert_eq!(combine(q(r(x)), r(q(x)), 1), t(x));
    }
    let gram: Vec<Vec<_>> = (0..4)
        .map(|i| (0..4).map(|j| mul(i, base(j))[0][3]).collect())
        .collect();
    assert_eq!(rank(gram), 4);
    for c in [1, 0] {
        let x = combine(base(1), t(base(2)), c);
        let mut rel = vec![];
        for j in 0..4 {
            let y = mul(j, x);
            rel.push(flat(y));
            rel.push(flat(t(y)))
        }
        let n = rank(rel.clone());
        let mut all = rel.clone();
        for i in 0..8 {
            all.push(flat(q(base(i))))
        }
        let qrank = rank(all) - n;
        let mut first = rel.clone();
        for i in 4..8 {
            first.push(flat(base(i)))
        }
        let nt = rank(first.clone()) - n;
        for y in rel {
            assert_eq!(y.len(), 8)
        }
        let mut rows = vec![];
        for i in 0..4 {
            // In M = H/H(q+c t r) use 1 and r as a basis in each order.
            let y = base([0, 2, 4, 6][i]);
            let z = q(y);
            let reduced = [
                z[0][0],
                z[0][2],
                z[1][0] + z[0][3],
                z[1][2] - c * z[0][1],
            ];
            let mut tests = vec![];
            for j in 0..4 {
                let b = mul(j, x);
                tests.push(flat(b));
                tests.push(flat(t(b)));
            }
            let mut rem = z;
            for j in 0..4 {
                rem = combine(rem, base([0, 2, 4, 6][j]), -reduced[j]);
            }
            tests.push(flat(rem));
            assert_eq!(rank(tests), n);
            rows.push(reduced.to_vec());
        }
        assert_eq!(rank(rows.clone()), qrank);
        assert_eq!((n, nt), (4, 2));
        let free = 4 - qrank;
        let high = 2 - rank(rows[2..].to_vec());
        let lifted = free - high;
        assert_eq!(lifted, if c == 1 { 0 } else { 1 });
        println!("x=q+{c} t r: dimension M/tM=2, special Hom generators=2, first-jet reductions={lifted}, rank q={qrank}");
    }
}
