fn rank(mut r: Vec<[i64; 9]>) -> usize {
    let mut e = 0;
    for i in 0..9 {
        if let Some(j) = (e..r.len()).find(|&j| r[j][i] != 0) {
            r.swap(e, j);
            for t in e + 1..r.len() {
                let n = r[t][i];
                let d = r[e][i];
                for k in 0..9 {
                    r[t][k] = d * r[t][k] - n * r[e][k]
                }
                fn gcd(a: i64, b: i64) -> i64 {
                    if b == 0 {
                        a.abs()
                    } else {
                        gcd(b, a % b)
                    }
                }
                let g = r[t].iter().copied().fold(0, gcd).max(1);
                for v in &mut r[t] {
                    *v /= g
                }
            }
            e += 1;
        }
    }
    e
}
fn main() {
    for j in [2, 3] {
        for z in [false, true] {
            for m in [0u32, 1, 3, 7, 15] {
                let mut rows = vec![];
                if z {
                    rows.push([1; 9])
                }
                for i in 0..512u32 {
                    if i.count_ones() == j && matches!((m ^ i).count_ones() % 4, 0 | 1) {
                        rows.push(std::array::from_fn(|k| i64::from(i >> k & 1 == 1)));
                    }
                }
                println!("form {j} only Z {z} mask {m} null {}", 9 - rank(rows));
            }
        }
    }
}
