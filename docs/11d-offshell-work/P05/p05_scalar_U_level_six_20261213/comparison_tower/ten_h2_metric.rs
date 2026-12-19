// Clifford signs, including noncontiguous slices. Four exterior bits.
fn sg(m: u32) -> i64 {
    1 - 2 * (m.count_ones() % 2) as i64
}
fn g(m: u32, i: u32) -> (u32, i64) {
    if i == 8 {
        return (m, sg(m));
    }
    let j = i % 4;
    if (m >> j) & 1 != i / 4 {
        return (m, 0);
    }
    (m ^ (1 << j), sg(m % (1 << j)))
}
fn pair(a: u32, b: u32) -> i64 {
    if a + b == 15 {
        sg(a & 10)
    } else {
        0
    }
}

fn test(a: u32, s: u32, j: u32, k: i64) -> i64 {
    let (x, u) = g(s, if j == 8 { 8 } else { j ^ 4 });
    let (y, v) = g(x, 4);
    pair(a, y) * u * v * if j == 8 { 1 } else { k }
}
fn main() {
    let mut bad = [0, 0];
    let mut checked = 0;
    for i in [1, 2, 3] {
        let t = |s| {
            let (z, d) = g(s, i);
            (z, d * sg(s))
        };
        for a in (1u32..16).step_by(2) {
            for s in (1u32..16).step_by(2) {
                let (u, x) = t(a);
                let (v, y) = t(s);
                for j in [1, 2, 3, 5, 6, 7, 8] {
                    for k in [1, 2] {
                        let lhs = x * test(u, s, j, k) + y * test(a, v, j, k);
                        let rhs = if j == i {
                            2 * test(a, s, 8, k)
                        } else if j == 8 {
                            -test(a, s, i + 4, k)
                        } else {
                            0
                        };
                        if lhs != rhs {
                            bad[k as usize - 1] += 1
                        }
                    }
                    checked += 1;
                }
            }
        }
    }
    println!("{checked} covariance entries, errors at scales 1,2: {bad:?}");
    assert!(bad[0] > 0 && bad[1] == 0);
    println!("rank {}", 48675u64 * 65536);
}
