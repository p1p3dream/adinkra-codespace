// Independent D6 half-spin check using sorted lists, column reduction
// and a second prime. Keep only coefficients avoiding the highest slot.
use std::collections::BTreeMap;
const P: i64 = 32003;
type W = [i32; 6];
fn weight(v: &[u8]) -> W {
    std::array::from_fn(|j| {
        1 + v
            .iter()
            .map(|x| if x & (32 >> j) == 0 { -1 } else { 1 })
            .sum::<i32>()
    })
}
fn step(v: &[u8], r: usize) -> Vec<(Vec<u8>, i64)> {
    let mut ans = vec![];
    for (i, &x) in v.iter().enumerate() {
        let y = if r == 5 {
            if x & 3 != 0 {
                continue;
            }
            x + 3
        } else {
            let b = 16 >> r;
            if x & (3 * b) != b {
                continue;
            }
            x + b
        };
        if v.contains(&y) {
            continue;
        }
        let mut u = v.to_vec();
        u[i] = y;
        let mut s = 1;
        for j in 0..u.len() {
            for k in 0..j {
                if u[k] > u[j] {
                    s = -s;
                }
            }
        }
        u.sort();
        ans.push((u, s));
    }
    ans
}
fn dim(w: W) -> i128 {
    let (mut a, mut b) = (1i128, 1i128);
    for i in 0..6 {
        for j in i + 1..6 {
            let r = 10 - 2 * i as i32;
            let s = 10 - 2 * j as i32;
            a *= i128::from((w[i] + r).pow(2) - (w[j] + s).pow(2));
            b *= i128::from(r * r - s * s);
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn kernel(cols: &[Vec<u8>]) -> usize {
    type Col = BTreeMap<(usize, Vec<u8>), i64>;
    let mut table = BTreeMap::<_, Col>::new();
    for v in cols {
        let mut col = Col::new();
        for r in 0..6 {
            for (u, s) in step(v, r) {
                if r == 5 {
                    for (z, t) in step(&u, r) {
                        *col.entry((r, z)).or_default() += s * t;
                    }
                } else {
                    *col.entry((r, u)).or_default() += s;
                }
            }
        }
        col.retain(|_, c| *c != 0);
        while let Some((k, &x)) = col.last_key_value() {
            if let Some(prev) = table.get(k) {
                let y = prev[k];
                for t in col.values_mut() {
                    *t = *t * y % P
                }
                for (i, &t) in prev {
                    let z = col.entry(i.clone()).or_default();
                    *z = (*z - x * t) % P;
                }
                col.retain(|_, c| *c != 0);
            } else {
                table.insert(k.clone(), col);
                break;
            }
        }
    }
    cols.len() - table.len()
}
fn main() {
    let h: Vec<u8> = (0u8..63).filter(|v| v.count_ones() % 2 == 0).collect();
    assert_eq!(h.len(), 31);
    let mut groups = BTreeMap::<W, Vec<Vec<u8>>>::new();
    for i in 0..31 {
        for j in 0..i {
            for k in 0..j {
                for l in 0..k {
                    let v = vec![h[l], h[k], h[j], h[i]];
                    let mut w = weight(&v);
                    w[5] = w[5].abs();
                    if w.windows(2).all(|x| x[0] >= x[1]) {
                        groups.entry(weight(&v)).or_default().push(v);
                    }
                }
            }
        }
    }
    let mut total = 0;
    for (w, cols) in groups {
        let k = kernel(&cols);
        total += dim(w) * k as i128;
        println!(
            "D6 {w:?}: {} columns, cap {k}, dimension {}",
            cols.len(),
            dim(w)
        );
    }
    assert_eq!(total, (28..=32).product::<i128>() / 120);
    println!("D6 total cap {total}");
    // Euler by direct Koszul dimensions, not the Hilbert numerator recurrence.
    let mut sums = [0i64; 2];
    let mut c = 1i64;
    for i in 0..=8 {
        for (j, x) in [1, 16, 70, 112, 70, 16, 1].iter().enumerate() {
            if i + j <= 8 {
                sums[(i + j) % 2] += c * x * (1 - 2 * (j as i64 % 2));
            }
        }
        c = c * (16 - i as i64) / (1 + i as i64);
    }
    assert_eq!(sums, [30152, 24288]);
    let smith = [(17408i64, 1), (2560, 2)];
    let length: i64 = smith.iter().map(|(n, m)| n * m).sum();
    let budget = 65 * 7 + 462 * 6;
    let vanishing = sums[0] - length - budget;
    assert_eq!(vanishing, 4397);
    assert!(sums[0] - 2 * length - budget < 0); // parity split matters
    println!(
        "Euler even/odd {sums:?} even order1 cap={budget} even primitive order >= {vanishing}"
    );
}
