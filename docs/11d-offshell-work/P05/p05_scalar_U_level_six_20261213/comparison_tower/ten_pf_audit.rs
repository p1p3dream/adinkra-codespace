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
// Integer coordinates are 1320 times the physical coefficients.
fn main() {
    let mut eq = vec![[11, 0, 0, 0, 0, 0, 0, 1i128]];
    let mut slope = [0i128; 7];
    for t in [0u32, 1, 3, 7, 15, 31] {
        let mut rows = [[0i128; 8]; 32];
        for i in 0..2048u32 {
            let Some(j) = [(0, 0), (2, 1), (3, 1), (3, 0), (4, 1), (4, 0), (2, 0)]
                .iter()
                .position(|&m| m == (i.count_ones(), i >> 10))
            else {
                continue;
            };
            let e = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            for (p, q) in [(0, t), (t, 0)] {
                let (x, c) = word(p, i);
                let (w, v) = word(x ^ 31 ^ t, i ^ 1024);
                rows[x as usize][j] += (e * c * v * pairing(q, w)) as i128;
            }
            if t == 0 {
                let (x, c) = word(0, i ^ 1024);
                let (r, d) = word(x, i);
                assert_eq!(r, 0);
                slope[j] += (e * c * d) as i128;
            }
        }
        let (r, c) = word(t, 1024);
        for a in &mut rows {
            a[7] = 2 * (pairing(0, r) * c) as i128;
        }
        eq.extend(rows);
    }
    let x = [120, -1056, -256, -129, -47, -8, -264];
    assert!(eq
        .iter()
        .all(|a| (0..7).map(|i| a[i] * x[i]).sum::<i128>() == 1320 * a[7]));
    let mut mat = [[0; 7]; 7];
    let mut basis = Vec::new();
    for (idx, a) in eq.iter().enumerate() {
        let mut r: [i128; 7] = a[..7].try_into().unwrap();
        for j in 0..7 {
            if r[j] == 0 {
                continue;
            }
            if mat[j][j] == 0 {
                mat[j] = r;
                basis.push(idx);
                break;
            }
            let q = r[j];
            for k in j..7 {
                r[k] = (r[k] * mat[j][j] - q * mat[j][k]) % 65521;
            }
        }
    }
    assert_eq!(basis.len(), 7);
    assert_eq!(slope, [1, 10, -45, 120, -120, 210, -45]);
    assert_eq!((0..7).map(|i| x[i] * slope[i]).sum::<i128>(), 1440);
    println!("independent rank seven indices {basis:?}; q={x:?}/1320, slope {slope:?} => 1440/5280 = 3/11");
}
