#[allow(dead_code)]
mod om {
    include!("../../p05_117_transverse_restriction_20261212/regular/controls4/gauge.rs");
    type X = [V; 6];
    type Z = i128;
    type Row = Vec<Z>;
    type Matrix = Vec<Row>;
    fn top(x: V, y: V) -> Z {
        (0usize..16)
            .map(|i| {
                let n: u32 = (0..4)
                    .filter(|&k| i & (1 << k) != 0)
                    .map(|k| ((!i) & ((1 << k) - 1)).count_ones())
                    .sum();
                (-1i128).pow(n) * x[i] * y[15 ^ i]
            })
            .sum()
    }
    fn opp(p: P) -> P {
        p.map(|x| x.map(|k| -k))
    }
    fn eps(i: usize) -> Z {
        [1, -1, -1, 1][i]
    }
    fn deriv(p: P, i: usize, x: V) -> V {
        op(p, i, -1, x)
    }
    fn h1(p: P, x: V) -> V {
        let d = |i, x| deriv(p, i, x);
        plus(d(1, chir(p, 2, d(0, x))), d(0, chir(p, 2, d(1, x))), -1)
    }
    fn div(p: P, x: X) -> V {
        (0..4).fold([0; 16], |z, i| plus(z, x[3 - i], eps(i) * p[i / 2][i % 2]))
    }
    fn comm(p: P, x: X) -> V {
        let d = |i, x| deriv(p, i, x);
        (0..4).fold([0; 16], |z, i| {
            let a = i / 2;
            let b = 2 + i % 2;
            let v = x[3 - i];
            plus(z, plus(d(a, d(b, v)), d(b, d(a, v)), -1), eps(i))
        })
    }
    fn terms(p: P, x: X, y: X) -> [Z; 6] {
        let px = div(opp(p), x);
        let py = div(p, y);
        [
            (0..4).map(|i| eps(i) * top(x[3 - i], h1(p, y[i]))).sum(),
            top(px, py),
            top(comm(opp(p), x), comm(p, y)),
            top(x[4], py) + top(px, y[4]),
            top(x[5], py) + top(px, y[5]),
            top(x[4], y[5]) + top(x[5], y[4]),
        ]
    }
    fn basis(p: P) -> Vec<X> {
        (0..72)
            .map(|j| {
                let mut x = [[0; 16]; 6];
                if j < 64 {
                    x[j / 16] = base(j % 16)
                } else if j < 68 {
                    x[4] = chir(p, 2, base(12 + j - 64)).map(|k| -k)
                } else {
                    x[5] = chir(p, 0, base(3 + 4 * (j - 68))).map(|k| -k)
                }
                x
            })
            .collect()
    }
    fn coords(x: X) -> Row {
        let mut y = x[..4].iter().flatten().copied().collect::<Vec<_>>();
        for j in 0..4 {
            y.push(x[4][j])
        }
        for j in 0..4 {
            y.push(x[5][4 * j])
        }
        y
    }
    fn gauge(p: P) -> Vec<X> {
        (0..64)
            .map(|j| {
                let mut l = [[0; 16]; 4];
                l[j / 16] = base(j % 16);
                old(p, l)
            })
            .collect()
    }
    fn gcd(mut a: Z, mut b: Z) -> Z {
        while b != 0 {
            (a, b) = (b, a % b)
        }
        a.abs()
    }
    fn reduce(a: &mut [Z]) {
        let g = a.iter().copied().fold(0, gcd);
        if g != 0 {
            for z in a {
                *z /= g
            }
        }
    }
    // Fraction-free echelon, primitive rows; then integral bases over Q.
    fn pivots(m: &Matrix) -> std::collections::BTreeMap<usize, Row> {
        let mut piv = std::collections::BTreeMap::<usize, Row>::new();
        for v in m {
            let mut a = v.clone();
            while let Some(j) = a.iter().position(|&k| k != 0) {
                if let Some(b) = piv.get(&j) {
                    let x = a[j];
                    for (u, z) in a.iter_mut().zip(b) {
                        *u = *u * b[j] - x * z
                    }
                    reduce(&mut a)
                } else {
                    reduce(&mut a);
                    piv.insert(j, a);
                    break;
                }
            }
        }
        piv
    }
    fn kernel(m: &Matrix) -> Matrix {
        let piv = pivots(m);
        (0..m[0].len())
            .filter(|j| !piv.contains_key(j))
            .map(|j| {
                let mut u = vec![0; m[0].len()];
                u[j] = 1;
                for (&i, v) in piv.iter().rev() {
                    let z = dot(v, &u);
                    for a in &mut u {
                        *a *= v[i]
                    }
                    u[i] = -z;
                    reduce(&mut u)
                }
                assert!(m.iter().all(|row| dot(row, &u) == 0));
                u
            })
            .collect()
    }
    fn dot(a: &[Z], b: &[Z]) -> Z {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b).map(|(x, y)| x * y).sum()
    }
    fn fix() -> Row {
        let p = [[1, 0], [0, 1]];
        let mut m = vec![];
        for x in gauge(opp(p)) {
            for y in basis(p) {
                m.push(terms(p, x, y).to_vec());
            }
        }
        let z = kernel(&m);
        assert_eq!(z.len(), 1);
        println!(
            "gauge radical fixes six-term relative normalization {:?}",
            z[0]
        );
        z[0].clone()
    }
    fn parity(j: usize) -> Z {
        (-1i128).pow((if j < 64 { j % 16 } else { j % 4 }).count_ones())
    }
    fn gsign(j: usize) -> Z {
        if j < 64 {
            -(-1i128).pow((j % 4).count_ones())
        } else if j < 68 {
            (-1i128).pow((j % 4).count_ones())
        } else {
            1
        }
    }
    fn transpose(m: &Matrix) -> Matrix {
        (0..m[0].len())
            .map(|j| m.iter().map(|a| a[j]).collect())
            .collect()
    }
    fn mv(m: &Matrix, v: &[Z]) -> Row {
        m.iter().map(|a| dot(a, v)).collect()
    }
    fn coeff(p: P, c: &Row) -> Matrix {
        let l = basis(opp(p));
        let r = basis(p);
        l.iter()
            .map(|&x| r.iter().map(|&y| dot(c, &terms(p, x, y))).collect())
            .collect()
    }
    fn charge(p: P, i: usize) -> Matrix {
        transpose(
            &basis(p)
                .iter()
                .map(|x| coords(x.map(|v| op(p, i, 1, v))))
                .collect(),
        )
    }
    fn cut(k: &Matrix, b: &[usize]) -> Matrix {
        b.iter()
            .map(|&i| b.iter().map(|&j| k[i][j]).collect())
            .collect()
    }
    fn p(t: Z) -> P {
        [[1, 0], [0, t]]
    }
    fn gauge_rows(u: P) -> Matrix {
        gauge(u).into_iter().map(coords).collect()
    }
    fn test(t: Z, c: &Row) -> Matrix {
        let p = p(t);
        let n = opp(p);
        let m = coeff(p, c);
        let reverse = coeff(n, c);
        for u in [p, n] {
            for (j, x) in basis(u).into_iter().enumerate() {
                for (k, &a) in coords(x).iter().enumerate() {
                    assert_eq!(a, i128::from(j == k))
                }
            }
        }
        for (a, b) in gauge_rows(p).iter().zip(gauge_rows(n)) {
            assert!(mv(&m, a).iter().all(|&x| x == 0));
            assert!(mv(&transpose(&m), &b).iter().all(|&x| x == 0));
            let z: Row = a.iter().enumerate().map(|(j, &v)| v * gsign(j)).collect();
            assert!(z == b || z.iter().zip(&b).all(|(x, y)| x == &-y));
        }
        let mut wrong = 0;
        for i in 0..4 {
            let q = charge(p, i);
            let r = charge(n, i);
            let qt = transpose(&q);
            let rt = transpose(&r);
            let mt = transpose(&m);
            for j in 0..72 {
                for k in 0..72 {
                    assert_eq!(m[j][k], parity(j) * reverse[k][j]);
                    assert_eq!(m[j][k], gsign(j) * gsign(k) * reverse[j][k]);
                    assert_eq!(
                        q[j][k] * gsign(j),
                        r[j][k] * gsign(k) * if i < 2 { -1 } else { 1 }
                    );
                    let a = dot(&m[j], &qt[k]);
                    let b = dot(&rt[j], &mt[k]);
                    assert_eq!(a, -parity(j) * b);
                    if a != b {
                        wrong += 1
                    }
                }
            }
        }
        assert!(wrong > 0);
        m
    }
    fn lift(b: &[usize], w: &Row) -> Row {
        let mut a = vec![0; 72];
        for (&j, &x) in b.iter().zip(w) {
            a[j] = x;
        }
        a
    }
    fn check_wave(b: &[usize], w: &Matrix) {
        let g = gauge_rows(p(0));
        let vectors: Matrix = w.iter().map(|z| lift(b, z)).collect();
        let mut whole = g.clone();
        whole.extend(vectors.clone());
        assert_eq!(rank(whole.clone()), 52);
        let q: Vec<_> = (0..4).map(|i| charge(p(0), i)).collect();
        for i in 0..4 {
            let add: Matrix = vectors.iter().map(|v| mv(&q[i], v)).collect();
            let mut m = g.clone();
            m.extend(add.clone());
            let d = rank(m) - 48;
            assert_eq!(d, [2, 0, 2, 0][i]);
            let mut bigger = whole.clone();
            bigger.extend(add);
            assert_eq!(rank(bigger), 52);
        }
        for v in &vectors {
            let a = mv(&q[0], &mv(&q[2], v));
            let z = mv(&q[2], &mv(&q[0], v));
            for j in 0..72 {
                assert_eq!(a[j] + z[j], 2 * v[j]);
            }
        }
        println!("on physical kernel modulo gauge: ranks Q0,Q1,Qbar0,Qbar1 = 2,0,2,0; active anticommutator 2I");
    }
    pub fn run() {
        let c = fix();
        assert_eq!(c, [6, -12, -1, -4, 4, 2]);
        let mut bad = 0;
        for i in 0..6 {
            let mut fault = c.clone();
            fault[i] *= -1;
            let m = coeff(p(1), &fault);
            if gauge_rows(p(1))
                .iter()
                .any(|v| mv(&m, v).iter().any(|&x| x != 0))
            {
                bad += 1
            }
        }
        assert_eq!(bad, 6);
        let piv = pivots(&gauge_rows(p(0)));
        assert_eq!(piv.len(), 48);
        let indices: Vec<_> = (0..72).filter(|j| !piv.contains_key(j)).collect();
        let mut k = vec![];
        for t in -5..=5 {
            k.push(test(t, &c))
        }
        println!("p=diag(1,t), t=-5..5: both gauge radicals, graded reciprocity, reversal, Ward 4x72x72 pass; six sign mutations and ungraded Ward rejected");
        let mut wv = vec![];
        for sign in [1, -1] {
            let b: Vec<_> = indices
                .iter()
                .copied()
                .filter(|&j| parity(j) == sign)
                .collect();
            assert_eq!(b.len(), 12);
            let zero = cut(&k[5], &b);
            let right = kernel(&zero);
            let left = kernel(&transpose(&zero));
            assert_eq!((right.len(), left.len()), (2, 2));
            for v in &right {
                wv.push(lift(&b, v));
            }
            // For these basis elements degree <=4, including the p-dependent chirals.
            let mut d = vec![vec![0; 12]; 12];
            for i in 0..12 {
                for j in 0..12 {
                    let mut values: Row = k.iter().map(|a| a[b[i]][b[j]]).collect();
                    d[i][j] = values[3] - 8 * values[4] + 8 * values[6] - values[7];
                    for _ in 0..5 {
                        values = values.windows(2).map(|x| x[1] - x[0]).collect()
                    }
                    assert!(values.iter().all(|&x| x == 0));
                }
            }
            let first: Matrix = left
                .iter()
                .map(|u| right.iter().map(|v| dot(u, &mv(&d, v))).collect())
                .collect();
            assert_eq!(rank(first.clone()), 2);
            let det = first[0][0] * first[1][1] - first[0][1] * first[1][0];
            println!("{}: 12 quotient, K(0) rank 10; 12 times first normal {:?}, determinant {} (scaled); elementary orders 0^10,1^2",if sign==1{"even"}else{"odd"},first,det);
        }
        let w: Matrix = wv
            .iter()
            .map(|v| indices.iter().map(|&j| v[j]).collect())
            .collect();
        check_wave(&indices, &w);
        println!("ordinary determinant order 2+2=4, active simple 2, generic simple 4; opposite modulus gcd(4,2*2)=4; superdet order 0 is not the test");
    }
}
fn main() {
    om::run()
}
