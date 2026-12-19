// Spinor-to-320 calculation: parity action on a monomial, not matrices.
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
// Vertex equations for S -> alternating form -> 320; parity on output is an overall row sign.
fn main() {
    let mut rows = std::collections::BTreeSet::new();
    for t in 0..32 {
        for u in 0..32 {
            let mut row = [0i64; 4];
            for i in 1..2048u32 {
                let Some(j) = [1, 3, 4, 5].iter().position(|&d| d == i.count_ones()) else {
                    continue;
                };
                let eps = if ((i >> 5) & 31).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                for (p, q) in [(0, t), (t, 0)] {
                    let (x, c) = word(p, i);
                    if x != u {
                        continue;
                    }
                    let (w, v) = word(x ^ 31 ^ t, i);
                    row[j] += (eps
                        * c
                        * v
                        * pairing(q, w)
                        * (11 * (i >> 10) as i32 - i.count_ones() as i32))
                        as i64;
                }
            }
            if row != [0; 4] {
                if row[0] < 0 {
                    row = row.map(|v| -v);
                }
                rows.insert(row);
            }
        }
    }
    println!("{rows:?}");
}
