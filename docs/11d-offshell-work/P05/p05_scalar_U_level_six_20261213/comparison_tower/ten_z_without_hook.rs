const P: i64 = 1009;
fn sign(a: u16, b: u16) -> i64 {
    let mut s = 1;
    for i in 0..9 {
        if a >> i & 1 == 1 && (b & ((1 << i) - 1)).count_ones() % 2 == 1 {
            s *= -1;
        }
    }
    s
}
fn main() {
    let mut base = std::collections::BTreeMap::<usize, Vec<i64>>::new();
    let mut insert = |mut v: Vec<i64>| {
        for i in (0..v.len()).rev() {
            if v[i] == 0 {
                continue;
            }
            if let Some(x) = base.get(&i) {
                let q = v[i];
                for j in 0..=i {
                    v[j] = (v[j] - q * x[j]) % P;
                }
            } else {
                let inv = (1..P).find(|q| (v[i] * q).rem_euclid(P) == 1).unwrap();
                for x in &mut v {
                    *x = *x * inv % P
                }
                base.insert(i, v);
                break;
            }
        }
        base.len()
    };
    let v: Vec<_> = (0u16..512)
        .filter(|m| m.count_ones() <= 2)
        .flat_map(|m| (0..9).map(move |i| (i, m, m ^ (1 << i))))
        .collect();
    let mut n = 0;
    for a in (0u16..512)
        .rev()
        .filter(|x| x.count_ones() <= 4 && sign(*x, *x) == 1)
    {
        for i in 0..8 {
            n = insert(
                v.iter()
                    .map(|&(j, m, _)| {
                        let q = 1u16 << j;
                        let s = sign(q, m)
                            * sign(q ^ m, a)
                            * sign(q ^ m ^ a, m)
                            * sign(q ^ a, q)
                            * sign(m, m);
                        s * (i64::from(i == j) - i64::from(i + 1 == j))
                    })
                    .collect(),
            );
        }
    }
    println!("raw rank {n}");
    for r in 0u16..512 {
        if r.count_ones() <= 1 {
            n = insert(
                v.iter()
                    .map(|&(i, _, s)| i64::from(s == r && i == 0))
                    .collect(),
            );
        }
    }
    for r in 0u16..512 {
        if r.count_ones() == 3 {
            let i = r.trailing_zeros() as usize;
            for j in i + 1..9 {
                if r >> j & 1 == 1 {
                    n = insert(
                        v.iter()
                            .map(|&(k, _, s)| {
                                i64::from(s == r) * (i64::from(k == i) - i64::from(k == j))
                            })
                            .collect(),
                    );
                }
            }
        }
    }
    println!("no H2 rank {n}, dimensions {}", 16 * (414 - n));
}
