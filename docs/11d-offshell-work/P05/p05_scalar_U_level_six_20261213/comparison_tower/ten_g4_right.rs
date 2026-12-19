// Independent signed contractions. Use unnormalized alternating products via Clifford multiplication minus metric traces.
type Int = i128;
fn parity(w: u32) -> Int {
    1 - 2 * Int::from(w.count_ones() % 2)
}
fn mate(i: u32) -> u32 {
    if i == 8 {
        8
    } else {
        (i + 4) % 8
    }
}
fn met(i: u32, j: u32) -> Int {
    if i != mate(j) {
        0
    } else if i == 8 {
        2
    } else {
        1
    }
}
fn op(mut x: u32, j: u32) -> (u32, Int) {
    if j == 8 {
        return (x, parity(x));
    }
    let b = 1 << (j % 4);
    if (x & b == 0) != (j < 4) {
        return (x, 0);
    }
    x ^= b;
    (x, parity(x & (b - 1)))
}
fn val(a: u32, mut b: u32, js: &[u32]) -> Int {
    let mut t = parity(a & 10);
    for &j in js.iter().rev() {
        let (y, c) = op(b, j);
        b = y;
        t *= c;
    }
    t * Int::from((a ^ b) == 15)
}
fn two(a: u32, b: u32, i: u32, j: u32) -> Int {
    2 * val(a, b, &[i, j]) - met(i, j) * val(a, b, &[])
}
fn three(a: u32, b: u32, i: u32, j: u32, k: u32) -> Int {
    3 * (2 * val(a, b, &[i, j, k]) - met(i, j) * val(a, b, &[k]) + met(i, k) * val(a, b, &[j])
        - met(j, k) * val(a, b, &[i]))
}
fn t(m: u32, a: u32) -> Int {
    parity(m >> (a + 1))
}
fn det(a: &[Vec<Int>]) -> Int {
    if a.is_empty() {
        return 1;
    }
    (0..a.len())
        .map(|i| {
            let b: Vec<_> = a[1..]
                .iter()
                .map(|r| {
                    let mut v = r.clone();
                    v.remove(i);
                    v
                })
                .collect();
            (1 - 2 * (i as Int % 2)) * a[0][i] * det(&b)
        })
        .sum()
}
fn perm(
    a: u32,
    b: u32,
    f: u32,
    u: u32,
    x: &mut [u32],
    k: usize,
    bad: bool,
    unit: bool,
) -> [Int; 4] {
    if k == x.len() {
        let mut r = [0; 4];
        if k == 4 {
            r[0] = two(a, b, x[0], x[1]) * two(f, u, x[2], x[3]);
            for h in 0..9 {
                r[3] += three(a, b, x[0], x[1], h)
                    * three(f, u, x[2], x[3], mate(h))
                    * if unit || h == 8 { 1 } else { 2 };
            }
        } else {
            r[1] = two(a, b, x[0], x[1]) * three(f, u, x[2], x[3], x[4]);
            r[2] = three(a, b, x[0], x[1], x[2]) * two(f, u, x[3], x[4]);
        }
        return r;
    }
    let mut r = [0; 4];
    for i in k..x.len() {
        x.swap(i, k);
        let v = perm(a, b, f, u, x, k + 1, bad, unit);
        x.swap(i, k);
        for j in 0..4 {
            r[j] += v[j] * if i == k || bad { 1 } else { -1 };
        }
    }
    r
}
fn read(unit: bool, wrong: bool, bad: bool) -> [[Int; 4]; 5] {
    let head = [
        (61432, 15, -1),
        (64492, 15, 1),
        (65002, 15, -1),
        (65212, 15, 1),
        (65242, 15, -1),
        (65254, 15, -1),
        (65257, 15, -4),
        (65258, 14, -1),
        (65260, 13, 1),
        (65272, 11, 1),
        (65512, 7, 1),
    ];
    let mut p = [[0; 4]; 5];

    for (m, f, n) in head {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            let l = m ^ (1 << a);
            for b in a + 1..16 {
                if l >> b & 1 == 0 {
                    continue;
                }
                let r = l ^ (1 << b);
                let c = n * if wrong { 1 } else { t(m, a) * t(l, b) };

                for (j, (rest, u)) in [(12280, 1), (16108, 3), (27628, 3), (28408, 7), (15848, 0)]
                    .into_iter()
                    .enumerate()
                {
                    let (d, v) = if j == 4 {
                        if r & rest != rest {
                            continue;
                        }
                        let v = (r ^ rest as u32).trailing_zeros();
                        assert!(v < 16);
                        (c * t(r, v), v)
                    } else {
                        if r != rest {
                            continue;
                        }
                        (-c, u)
                    };
                    for (k, y) in [(4, 4), (5, 12)] {
                        let mut x = [4, 5, 6, 7, 8];
                        let z = perm(a, b, f, v, &mut x[..k], 0, bad, unit);
                        for i in 0..4 {
                            assert_eq!(z[i] % y, 0);
                            p[j][i] += d * z[i] / y;
                        }
                    }
                }
            }
        }
    }
    p
}
fn main() {
    for j in 0..4 {
        let p = read(j == 1, j == 2, j == 3);
        let d = det(&p[..4].iter().map(|v| v.to_vec()).collect::<Vec<_>>());
        println!("case {j} {p:?} det {d}");
        assert_eq!(
            p == [
                [0, 0, -12, -108],
                [0, 0, 12, -36],
                [-4, -12, -12, -36],
                [-4, 0, -12, -72],
                [4, -12, -12, 36]
            ],
            j == 0
        );
    }
}
