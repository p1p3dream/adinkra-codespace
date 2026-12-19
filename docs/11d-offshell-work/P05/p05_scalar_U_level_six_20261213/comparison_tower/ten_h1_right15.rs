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
fn read(unit: bool, wrong: bool) -> ([[Int; 3]; 1], Int) {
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
    let mut p = [[0; 3]; 1];
    let mut z = 0;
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
                if r & 56800 == 56800 {
                    let k = (r ^ 56800u32).trailing_zeros();
                    for i in 0..9 {
                        z += c
                            * t(r, k)
                            * if i == 8 { 1 } else { 2 }
                            * two(a, b, 4, i)
                            * two(f, k, 4, mate(i));
                    }
                }
                for (row, (rest, u)) in [(32232, 1)].into_iter().enumerate() {
                    if r != rest {
                        continue;
                    }

                    for (i, j, s) in [(4, 4, 1)] {
                        for k in 0..9 {
                            let scale = |h| if unit || h == 8 { 1 } else { 2 };
                            let d = c * s * scale(k);
                            p[row][1] -= d * two(a, b, i, k) * two(f, u, j, mate(k));
                            for h in 0..9 {
                                p[row][2] -= d
                                    * scale(h)
                                    * three(a, b, i, k, h)
                                    * three(f, u, j, mate(k), mate(h));
                            }
                        }
                    }
                }
            }
        }
    }
    for row in &mut p {
        assert_eq!(row[2] % 2, 0);
        row[2] /= 2
    }
    (p, z)
}
fn main() {
    let goal = ([[0, -4, -36]], -24);
    for (u, w) in [(false, false), (true, false), (false, true)] {
        let ans = read(u, w);
        println!("unit={u} unsigned={w} {ans:?}");
        if !u && !w {
            assert_eq!(ans, goal)
        }
    }
}
