// Whole-sector fifth column, no complementary 8-operator formulas or elimination.
use std::fs;
fn det(m: &[[i128; 5]; 5]) -> i128 {
    let mut z = 0;
    for i in 0..3125 {
        let mut code = i;
        let mut mask = 0u32;
        let mut a = 1;
        for row in m {
            let j = code % 5;
            code /= 5;
            if mask >> j & 1 == 1 {
                a = 0;
                break;
            }
            if (mask >> (j + 1)).count_ones() % 2 == 1 {
                a = -a;
            }
            mask |= 1 << j;
            a *= row[j];
        }
        z += a;
    }
    z
}
fn nums(s: &str) -> Vec<i128> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|v| !v.is_empty())
        .map(|v| v.parse().unwrap())
        .collect()
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let old = fs::read_to_string(&args[1]).unwrap();
    let scales: Vec<_> = old
        .lines()
        .find_map(|x| x.strip_prefix("exact coordinates of the scaled 56 projectors "))
        .map(nums)
        .unwrap();
    assert_eq!(scales.len(), 44);
    let mut even = [0; 22];
    for k in [0, 9, 12, 17, 21] {
        even[k] = 2;
    }
    for k in [5, 7] {
        even[k] = 1;
    }
    let mut odd = [0; 22];
    for k in [3, 14, 20] {
        odd[k] = 2;
    }
    for k in [6, 8] {
        odd[k] = 1;
    }
    let b = fs::read(&args[2]).unwrap();
    let i32at = |k| i32::from_le_bytes(b[k..k + 4].try_into().unwrap()) as i128;
    let mut off = 4;
    let mut m = vec![[0; 2]; 65536];
    for i in 0..22 {
        let n = i32at(off);
        off += 4;
        for _ in 0..n {
            let row = &mut m[256 * b[off] as usize + b[off + 1] as usize];
            row[0] += even[i] * i32at(off + 2);
            row[1] += odd[i] * i32at(off + 2);
            off += 6;
        }
    }
    assert_eq!(off, b.len());
    for i in 0usize..65536 {
        let mut expect = [0, 0];
        let x = i / 256;
        if x == i % 256 && x.count_ones() % 2 == 0 {
            expect[(x & 225).count_ones() as usize % 2] = 2;
        }
        assert_eq!(m[i], expect);
    }
    for (arg, p, d) in [(3, 65521i128, 4685), (4, 65537, 4996)] {
        let tab = fs::read_to_string(&args[arg]).unwrap();
        let mut mat = [[0i128; 5]; 5];
        let mut dual = mat;
        for (i, (u, mask)) in [
            (31, 65311u16),
            (31, 65390),
            (31, 65438),
            (31, 65453),
            (47, 65327),
        ]
        .into_iter()
        .enumerate()
        {
            assert_eq!(mask.count_ones(), 13);
            let line = tab
                .lines()
                .find_map(|r| r.strip_prefix(&format!("0 {u} {mask} ")))
                .unwrap();
            let v = nums(line);
            assert_eq!(v.len(), 49);
            if i < 4 {
                let r = old
                    .lines()
                    .find_map(|r| r.strip_prefix(&format!("p={p} [0, {u}, {mask}] ")))
                    .unwrap();
                mat[i][..4].copy_from_slice(&nums(r));
            } else {
                for j in 0..4 {
                    mat[i][j] = (0..22)
                        .map(|k| scales[2 * k + j % 2] * v[27 * (j / 2) + k])
                        .sum::<i128>()
                        .rem_euclid(p);
                }
            }
            dual[i] = mat[i];
            mat[i][4] = (0..22).map(|k| v[k] * even[k]).sum::<i128>() % p;
            dual[i][4] = (0..22).map(|k| v[k] * odd[k]).sum::<i128>() % p;
            assert_eq!((dual[i][4] + mat[i][4]) % p, 0);
        }
        let x = det(&mat).rem_euclid(p);
        let y = det(&dual).rem_euclid(p);
        assert_eq!(4 * x % p, d * 64i128.pow(4) % p);
        assert_eq!(y, p - x);
        let mut merged = mat;
        for i in 0..5 {
            merged[i][4] += dual[i][4];
        }
        assert_eq!(det(&merged).rem_euclid(p), 0);
        mat[4][4] *= -1;
        assert_ne!(det(&mat).rem_euclid(p), x);
        println!("p {p}: 512,512,512,512,2 whole-sector determinants {x} {y}, scale-8 results {d} {}; merged-sector and fifth-sign mutations detected",p-d);
    }
}
