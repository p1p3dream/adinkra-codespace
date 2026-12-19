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
fn volume(a: u32, b: u32, f: u32, u: u32, x: &mut [u32; 6], pos: usize, bad: bool) -> Int {
    if pos == 6 {
        return three(a, b, x[0], x[1], x[2]) * three(f, u, x[3], x[4], x[5]);
    }
    let mut s = 0;
    for i in pos..6 {
        x.swap(i, pos);
        s += if bad || i == pos { 1 } else { -1 } * volume(a, b, f, u, x, pos + 1, bad);
        x.swap(i, pos);
    }
    s
}
fn read(unit: bool, wrong: bool, bad: bool) -> [[Int; 4]; 4] {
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
    let mut p = [[0; 4]; 4];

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

                for (row, (rest, u)) in [(16360, 1), (28536, 0), (28600, 1), (28648, 3)]
                    .into_iter()
                    .enumerate()
                {
                    if r != rest {
                        continue;
                    }
                    p[row][0] += c * three(a, b, 4, 5, 6) * val(f, u, &[]);
                    for (i, j, k) in [(4, 5, 6), (5, 6, 4), (6, 4, 5)] {
                        for h in 0..9 {
                            let d = c * if unit || h == 8 { 1 } else { 2 };
                            p[row][1] -= d * two(a, b, i, h) * three(f, u, j, k, mate(h));
                            p[row][2] -= d * three(a, b, j, k, h) * two(f, u, i, mate(h));
                        }
                    }
                    let w = volume(a, b, f, u, &mut [4, 5, 6, 3, 7, 8], 0, bad);
                    assert_eq!(w % 36, 0);
                    p[row][3] -= c * w / 36;
                }
            }
        }
    }
    p
}
fn main() {
    let q = [
        [0, 0, 24, -36],
        [6, 0, -36, 18],
        [0, -24, -12, 18],
        [0, 12, -24, 18],
    ];
    for i in 0..4 {
        let r = read(i == 1, i == 2, i == 3);
        let v = det(&r.map(|x| x.to_vec()));
        println!("mutation {i} {r:?} determinant {v}");
        assert_eq!(r == q, i == 0);
        if i == 0 {
            assert_ne!(v, 0)
        }
    }
}
