// Check the proposed operators as intertwiners in the isotropic frame.
// No Casimir calculation or linear system from the primary test is used.
use std::fs;
type Matrix = Vec<Vec<i64>>;
fn zero() -> Matrix {
    vec![vec![0; 128]; 128]
}
fn prod(x: &Matrix, y: &Matrix) -> Matrix {
    let mut m = zero();
    for i in 0..128 {
        for j in 0..128 {
            if x[i][j] != 0 {
                for k in 0..128 {
                    m[i][k] += x[i][j] * y[j][k];
                }
            }
        }
    }
    m
}
const C: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn apply(l: usize, mask: usize) -> (usize, i64) {
    let mut neg = false;
    for (k, &i) in C.iter().enumerate() {
        let occ = mask >> k & 1 == 1;
        if i == l || i + l == 15 {
            let x = if i == l {
                if occ {
                    0
                } else {
                    1
                }
            } else if occ {
                2 * H[l]
            } else {
                0
            };
            return (mask ^ (1 << k), if neg { -x } else { x });
        }
        neg ^= occ;
    }
    unreachable!()
}
fn det(rows: &[Vec<i128>], bits: usize) -> i128 {
    if rows.is_empty() {
        return 1;
    }
    let mut sum = 0;
    let mut sign = 1;
    for (j, v) in rows[0].iter().enumerate() {
        if bits >> j & 1 == 1 {
            sum += sign * v * det(&rows[1..], bits ^ (1 << j));
            sign = -sign;
        }
    }
    sum
}
fn d5() {
    // D5 to B4 to D4 in doubled coordinates; positive final sign only.
    for l in [[1, 1, 1, 1, 1], [3, 1, 1, 1, 1], [3, 3, 1, 1, 1]] {
        let mut n = [0; 3];
        for a in (l[1]..=l[0]).step_by(2) {
            for b in (l[2]..=l[1]).step_by(2) {
                for i in (b..=a).step_by(2) {
                    for j in (1..=b).step_by(2) {
                        n[(i + j - 2) / 2] += 1;
                    }
                }
            }
        }
        let mut d = 1i128;
        let mut q = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                let x = (8 - 2 * i) as i128;
                let y = (8 - 2 * j) as i128;
                d *= (x + l[i] as i128).pow(2) - (y + l[j] as i128).pow(2);
                q *= x * x - y * y;
            }
        }
        assert_eq!(d, q * 2 * (8 * n[0] + 56 * n[1] + 160 * n[2]));
        println!(
            "D5 {:?} dim {}: per D4 chirality [8,56,160] {:?}",
            l,
            d / q,
            n
        );
        assert_eq!(
            n,
            match d / q {
                16 => [1, 0, 0],
                144 => [2, 1, 0],
                560 => [1, 2, 1],
                _ => panic!(),
            }
        );
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let raw = fs::read(&args[1]).unwrap();
    let bank = fs::read(&args[2]).unwrap();
    let g = |a: usize, r: usize, s: usize| {
        let i = 72 + 2048 * a + 64 * r + 2 * s;
        i16::from_le_bytes([raw[i], raw[i + 1]]) as i64
    };
    let co: [[i64; 22]; 2] = [
        [
            8, 0, 0, 0, -1, 3, 0, 4, 0, 6, -1, -2, 6, 0, 0, 1, -2, 6, 0, 0, 0, 8,
        ],
        [
            0, -1, 2, 6, 0, 0, 3, 0, 4, 0, 0, 0, 0, -1, 6, 0, 0, 0, -1, -1, 6, 0,
        ],
    ];
    let mut z = [zero(), zero()];
    let val = |i| i32::from_le_bytes(bank[i..i + 4].try_into().unwrap()) as i64;
    let mut pos = 4;
    assert_eq!(val(0), 22);
    for k in 0..22 {
        let n = val(pos);
        pos += 4;
        for _ in 0..n {
            let (i, j) = (bank[pos] as usize, bank[pos + 1] as usize);
            for h in 0..2 {
                z[h][i >> 1][j >> 1] += co[h][k] * val(pos + 2);
            }
            pos += 6;
        }
    }
    assert_eq!(pos, bank.len());
    for m in &z {
        let m2 = prod(m, m);
        for i in 0..128 {
            for j in 0..128 {
                assert_eq!(m2[i][j], 8 * m[i][j]);
            }
        }
        assert_eq!((0..128).map(|i| m[i][i]).sum::<i64>(), 8 * 56);
    }
    assert!(prod(&z[0], &z[1]) == zero() && prod(&z[1], &z[0]) == zero());
    let axes = [2, 3, 4, 5, 7, 8, 9, 10];
    for (n, &a) in axes.iter().enumerate() {
        for &b in &axes[..n] {
            let mut j = zero();
            for i in 0..16 {
                for u in 0..16 {
                    let t = H[i]
                        * (0..32)
                            .map(|k| g(a, u, k) * g(b, k, i) - g(b, u, k) * g(a, k, i))
                            .sum::<i64>();
                    if t == 0 {
                        continue;
                    }
                    for mask in 0usize..256 {
                        if mask.count_ones() % 2 == 0 {
                            let (s, x) = apply(15 - i, mask);
                            let (r, y) = apply(u, s);
                            j[r / 2][mask / 2] += t * x * y;
                        }
                    }
                }
            }
            for m in &z {
                assert!(prod(&j, m) == prod(m, &j));
            }
        }
    }
    println!("two orthogonal projectors scaled by 8; trace 448 each; 56 isotropic intertwining checks passed");
    for (idx, p, expect) in [(3, 65521i128, 50828), (4, 65537, 21407)] {
        let input = fs::read_to_string(&args[idx]).unwrap();
        let mut rows = vec![];
        for mask in [65311u32, 65390, 65438, 65453] {
            assert_eq!(mask.count_ones(), 13);
            let mut lines = input
                .lines()
                .filter_map(|l| l.strip_prefix(&format!("0 31 {mask} [")));
            let r: Vec<i128> = lines
                .next()
                .unwrap()
                .strip_suffix(']')
                .unwrap()
                .split(',')
                .map(|x| x.trim().parse().unwrap())
                .collect();
            assert!(lines.next().is_none());
            assert_eq!(r.len(), 49);
            let mut a = vec![];
            for base in [0, 27] {
                for h in &co {
                    a.push((0..22).map(|k| r[base + k] * h[k] as i128).sum::<i128>());
                }
            }
            rows.push(a);
        }
        let v = det(&rows, 15).rem_euclid(p);
        assert_eq!(v * 64i128.pow(4) % p, expect);
        assert_ne!(v, 0);
        rows[1].swap(0, 1);
        assert_ne!(det(&rows, 15).rem_euclid(p), v);
        println!("p={p}: direct determinant at scale 8 is {v}; scale 512 gives {expect}; crossed chirality rejected");
    }
    d5();
}
