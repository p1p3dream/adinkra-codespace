// Independent two-row calculation: parity action on a monomial, not matrices.
// Mask i encodes occupied positions. Ordered words use decreasing operators
// (first applied is the least index).
fn word(mut x: u32, i: u32) -> (u32, i32) {
    let mut a = 1;
    for j in 0..11 {
        if i >> j & 1 == 0 {
            continue;
        }
        let b = 1 << (j % 5);
        if j == 10 {
            if x.count_ones() % 2 == 1 {
                a = -a;
            }
            continue;
        }
        if (x & (b - 1)).count_ones() % 2 == 1 {
            a = -a;
        }
        if j >= 5 && x & b != 0 {
            a = -a;
        }
        x ^= b;
    }
    (x, a)
}
fn pairing(t: u32, y: u32) -> i32 {
    if t ^ y != 31 {
        return 0;
    }
    let k = t.count_ones();
    let crossings = (0..5)
        .filter(|j| t >> j & 1 != 0)
        .map(|j| (y & ((1 << j) - 1)).count_ones())
        .sum::<u32>();
    if (k * (k + 1) / 2 + crossings) % 2 == 0 {
        1
    } else {
        -1
    }
}
fn main() {
    let mut eq = vec![];
    let mut slope = [0i64; 8];
    for s in 0..32u32 {
        for t in s..32 {
            let mut a = [[0i64; 9]; 32];
            for i in 0..2048u32 {
                let Some(j) = [
                    (0, 0),
                    (2, 1),
                    (3, 1),
                    (3, 0),
                    (4, 1),
                    (4, 0),
                    (2, 0),
                    (5, 1),
                ]
                .iter()
                .position(|&v| v == (i.count_ones(), i >> 10)) else {
                    continue;
                };
                let e = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                for (p, q) in [(s, t), (t, s)] {
                    let (x, c) = word(p, i);
                    let (w, v) = word(x ^ s ^ t ^ 31, i ^ 1024);
                    a[x as usize][j] += (e * c * v * pairing(q, w)) as i64;
                }
                if s == 0 && t == 0 {
                    let (x, c) = word(0, i ^ 1024);
                    let (y, v) = word(x, i);
                    assert_eq!(y, 0);
                    slope[j] += (e * c * v) as i64;
                }
            }
            let (x, c) = word(t, 1024);
            for r in &mut a {
                r[8] = (2 * c * pairing(s, x)) as i64;
            }
            eq.extend(a);
        }
    }
    let mut end = [0; 9];
    for i in 0..8 {
        end[i] = 11 * slope[i];
    }
    end[8] = -36;
    println!("slope {slope:?}");
    eq.push(end);
    let a = [300, -1056, -244, -141, -35, -20, -264, 0];
    let b = [30, 24, 6, 1, 3, 0, 4, 2];
    let test = |a: [i64; 8], k: i64| {
        eq.iter()
            .all(|r| (0..8).map(|i| r[i] * a[i]).sum::<i64>() == k * r[8])
    };
    assert!(test(a, 1320) && test(b, 0));
    for j in 0..8 {
        let mut v = a;
        v[j] += 1;
        assert!(!test(v, 1320));
    }
    for prime in [65521, 65519] {
        let mut base = [[0i64; 7]; 7];
        let mut pivots = vec![];
        for (i, r) in eq.iter().enumerate().rev() {
            let mut u: [i64; 7] = r[..7].try_into().unwrap();
            for j in 0..7 {
                if u[j] == 0 {
                    continue;
                }
                if base[j][j] == 0 {
                    base[j] = u;
                    pivots.push(i);
                    break;
                }
                let z = u[j];
                for k in j..7 {
                    u[k] = (u[k] * base[j][j] - base[j][k] * z) % prime;
                }
            }
        }
        assert_eq!(pivots.len(), 7);
        println!("{prime} {pivots:?}");
    }
    println!(
        "{} rows include contraction; q=({a:?})/1320 + ({b:?}) q7/2; eight mutations rejected",
        eq.len()
    );
}
