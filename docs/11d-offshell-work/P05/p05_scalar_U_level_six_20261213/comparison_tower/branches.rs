// SL3 x SL2 census. Allow all same-type cancellations between distinct
// SL5 irreducible types, even if the central weight would forbid them.
type R = [i32; 10];
// 1,3,3*,2,3x2,3*x2,6,6*,8,Sym^2(2)
const TYPES: [R; 8] = [
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 1, 1, 0, 0, 0, 0, 0, 0],
    [1, 0, 1, 0, 1, 0, 0, 0, 0, 0],
    [1, 1, 0, 0, 0, 1, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 1, 0, 0, 1],
    [0, 0, 0, 0, 0, 1, 0, 1, 0, 1],
    [1, 0, 0, 0, 1, 1, 0, 0, 1, 1],
];
const DIM: [i32; 8] = [1, 5, 5, 10, 10, 15, 15, 24];
fn main() {
    let mut small = Vec::new();
    for n in 0i64..256 {
        let d: [i64; 4] = std::array::from_fn(|j| n / 4i64.pow(j as u32) % 4);
        let (mut a, mut b) = (1, 1);
        for i in 0..4 {
            for j in i + 1..=4 {
                let z = (j - i) as i64;
                a *= z + d[i..j].iter().sum::<i64>();
                b *= z;
            }
        }
        if a <= 34 * b {
            small.push((a / b) as i32);
        }
    }
    small.sort();
    assert_eq!(small, DIM);
    let mut out = Vec::new();
    scan(7, 34, [0; 8], &mut out);
    out.sort();
    println!("(k,inventory, smooth singlets, smooth doublets)");
    for item in &out {
        println!("{item:?}");
    }
}
fn scan(j: usize, cap: i32, mut v: [i32; 8], out: &mut Vec<(i32, [i32; 8], i32, i32)>) {
    for z in 0..=cap / DIM[j] {
        v[j] = z;
        if j != 0 {
            scan(j - 1, cap - z * DIM[j], v, out);
            continue;
        }
        let k = 34 - cap + z;
        if k == 0 || k % 2 != 0 {
            continue;
        }
        // If the smooth vacuum contained a 3 or dual (size <=4), both an 8 and a 6 or dual
        // would be required in its product with exterior 3. This costs at least 39.
        // SL2 irreps of size >=3 would need (3,3) or larger, absent.
        for a in 0..=k / 8 {
            for b in 0..=(k / 8 - a) / 2 {
                let desired = [2 * a, a, a, 2 * b, b, b, 0, 0, 0, 0];
                let mut ok = true;
                for (r, t) in desired.into_iter().enumerate() {
                    let inv: Vec<_> = (0..8).map(|i| v[i] * TYPES[i][r]).collect();
                    let n = inv.iter().sum::<i32>();
                    if n < t || (n - t) % 2 != 0 || 2 * inv.iter().max().unwrap() > n + t {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    out.push((k, v, a, b));
                }
            }
        }
    }
}
