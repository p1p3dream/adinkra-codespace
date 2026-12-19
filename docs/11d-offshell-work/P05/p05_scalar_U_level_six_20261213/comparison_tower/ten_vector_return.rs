include!("../minimal_tower/edge641/nucleus.inc");
fn sigma(x: usize, i: usize) -> i64 {
    1 - 2 * ((x & ((1 << i) - 1)).count_ones() % 2) as i64
}
type R = [i64; 8];
fn main() {
    let g = gamma();
    let blade: Vec<G> = (0usize..512)
        .map(|i| {
            (0..9)
                .filter(|j| i >> j & 1 != 0)
                .fold(eye(), |b, j| mul(b, g[j]))
        })
        .collect();
    let mut a = vec![];
    let q = 0;
    for v in 0..9 {
        for w in 1..16 {
            let mut z = [[0i64; 8]; 144];
            z[16 * v + w][7] = 1;
            for (u, b) in blade.iter().enumerate() {
                let k = u.count_ones() as usize;
                if k != 2 && k != 3 {
                    continue;
                }
                if b[q].unsigned_abs() as usize != w + 1 {
                    continue;
                }
                let eps = b[q].signum() as i64;
                let h = u ^ (1 << v);
                let low = (u >> v) & 1 == 1;
                let num = if low { 10 - k } else { k + 1 };
                let l = if low { k - 2 } else { k };
                if k == 2 && low {
                    z[16 * (h.trailing_zeros() as usize) + q][6] += eps * sigma(u, v)
                }
                for j in 0..9 {
                    if (h >> j & 1 == 0) != low {
                        continue;
                    }
                    let m = h ^ (1 << j);
                    let y = blade[m][q];
                    let index = j * 16 + y.unsigned_abs() as usize - 1;
                    let c = y.signum() as i64 * eps * sigma(h, v) * sigma(h, j);
                    z[index][l] += c;
                    z[index][k + 2] -= c * (168 / num as i64);
                    if j == v {
                        z[index][k + 2] += c * 168
                    }
                }
            }
            for s in 0..16 {
                for i in 1..9 {
                    let e = g[i][s];
                    let f = g[0][s];
                    let r: R = std::array::from_fn(|j| {
                        e.signum() as i64 * z[16 * i + e.unsigned_abs() as usize - 1][j]
                            - f.signum() as i64 * z[f.unsigned_abs() as usize - 1][j]
                    });
                    if r != [0; 8] {
                        a.push(r)
                    }
                }
            }
        }
    }
    a.sort();
    a.dedup();
    let gcd = |mut a: i64, mut b: i64| {
        while b != 0 {
            (a, b) = (b, a % b)
        }
        a.abs()
    };
    let rank = |mask: u32| {
        let mut b = Fmap::<usize, R>::new();
        for &r in &a {
            let mut x = r;
            for j in 0..8 {
                if mask >> j & 1 == 0 || x[j] == 0 {
                    continue;
                }
                if let Some(y) = b.get(&j) {
                    x = std::array::from_fn(|k| x[k] * y[j] - y[k] * x[j]);
                    let d = x.iter().copied().fold(0, gcd).max(1);
                    x = x.map(|v| v / d)
                } else {
                    b.insert(j, x);
                    break;
                }
            }
        }
        b.len()
    };
    println!("{} distinct rows; rank {}", a.len(), rank(255));
    let mut solutions = vec![];
    for i in 0..64 {
        if rank(i + 64) == rank(i + 192) && solutions.iter().all(|&j| i & j != j) {
            solutions.push(i);
            println!("allowed G1 G2 G3 G4 H2 H3 {i:06b} (little endian labels)");
        }
    }
    for r in a.iter().take(6) {
        println!("{r:?}")
    }
}
