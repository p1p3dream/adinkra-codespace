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
    pub fn vertex() {
        let origin = [[0, 0], [0, 0]];
        assert_ne!(origin, p(0));
        let k = coeff(origin, &vec![6, -12, -1, -4, 4, 2]);
        let g = gauge_rows(origin);
        let mut answer = vec![];
        for b in [1, -1] {
            let v = (0..72).filter(|&j| parity(j) == b).collect::<Vec<_>>();
            let gb: Matrix = g
                .iter()
                .map(|r| v.iter().map(|&j| r[j]).collect())
                .collect();
            let kb = cut(&k, &v);
            let gauge = pivots(&gb).len();
            let rank = pivots(&kb).len();
            assert!(gb.iter().all(|r| mv(&kb, r).iter().all(|&n| n == 0)));
            let h = v.len() - gauge - rank;
            answer.push((v.len(), gauge, rank, h));
            println!(
                "parity {b}: raw {}, gauge {gauge}, quotient {}, auxiliary {rank}, cohomology {h}",
                v.len(),
                v.len() - gauge
            );
        }
        assert_eq!(answer, vec![(36, 20, 6, 10), (36, 20, 0, 16)]);
        let mut images = vec![];
        for i in 0..4 {
            let q = charge(origin, i);
            for col in transpose(&q) {
                assert!(mv(&k, &col).iter().all(|&n| n == 0));
                images.push(col);
            }
            let mut gg = g.clone();
            for z in &g {
                gg.push(mv(&q, z));
            }
            assert_eq!(pivots(&gg).len(), 40);
        }
        let heads = [15, 31, 47, 63, 67, 71];
        let rows = pivots(&k);
        assert_eq!(rows.keys().copied().collect::<Vec<_>>(), heads);
        assert_eq!(pivots(&images).len(), 66);
        assert_eq!(pivots(&k).len(), 6);
        assert_eq!(pivots(&cut(&k, &heads)).len(), 6);
        println!("all Q images together = kinetic kernel, dim 66; quotient auxiliary head {:?}, kinetic units 6",heads);
        // SU(2) characters at generic timelike momentum: symmetric square of 1+3
        // minus vector; vector-spinor minus spinor. Retain the two scalar
        // auxiliaries and the four-vector in the even part.
        // Clebsch-Gordan with weights in units of 1/2.
        let rep = |n: i32| (-n..=n).step_by(2).collect::<Vec<_>>();
        let product = |a: &[i32], b: &[i32]| {
            a.iter()
                .flat_map(|x| b.iter().map(move |y| x + y))
                .collect::<Vec<_>>()
        };
        let mut v = rep(2);
        v.push(0);
        let spin = [rep(1), rep(1)].concat();
        let mut h = vec![];
        for i in 0..4 {
            for j in 0..=i {
                h.push(v[i] + v[j]);
            }
        }
        let sub = |mut a: Vec<i32>, b: &[i32]| {
            for w in b {
                a.remove(a.iter().position(|y| y == w).unwrap());
            }
            a
        };
        let mut even = [sub(h, &v), v.clone(), vec![0, 0]].concat();
        let mut odd = sub(product(&v, &spin), &spin);
        let mut ee = [product(&rep(1), &rep(3)), rep(0), rep(0), rep(0), rep(0)].concat();
        let mut oo = [rep(3), rep(3), rep(1), rep(1)].concat();
        even.sort();
        odd.sort();
        ee.sort();
        oo.sort();
        println!("even {even:?} odd {odd:?}");
    }
}
fn main() {
    om::vertex()
}
