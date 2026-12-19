const P: i64 = 65521;
fn rank(mut a: Vec<Vec<i64>>) -> usize {
    let mut k = 0;
    for i in 0..a[0].len() {
        if let Some(p) = (k..a.len()).find(|&j| a[j][i] != 0) {
            a.swap(k, p);
            let (x, y) = a.split_at_mut(k + 1);
            let b = &x[k];
            for r in y {
                let q = r[i];
                if q != 0 {
                    for l in i..b.len() {
                        r[l] = (b[i] * r[l] - q * b[l]) % P;
                    }
                }
            }
            k += 1;
        }
    }
    k
}
fn main() {
    let v: Vec<_> = (0..9)
        .flat_map(|i| {
            (0u16..512)
                .filter(move |&r| (r ^ (1 << i)).count_ones() <= 2)
                .map(move |r| (i, r))
        })
        .collect();
    assert_eq!(v.len(), 414);
    let mut a = vec![];
    for g in 0u16..512 {
        if matches!(g.count_ones(), 0 | 1 | 4) {
            for i in 0..8 {
                a.push(
                    v.iter()
                        .map(|&(j, r)| {
                            (i64::from(j == i) - i64::from(j == 8))
                                * (1 - 2
                                    * (((g & r).count_ones() + g.count_ones() * r.count_ones())
                                        as i64
                                        % 2))
                        })
                        .collect(),
                );
            }
        }
    }
    for r in 0u16..512 {
        if matches!(r.count_ones(), 0 | 1 | 3) {
            a.push(v.iter().map(|&(_, s)| i64::from(s == r)).collect());
        }
    }
    let rows = a.len();
    let n = rank(a);
    println!(
        "{rows} rows {n}/414, residual {} dims {}",
        414 - n,
        16 * (414 - n)
    );
}
