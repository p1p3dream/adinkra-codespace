fn lower(v: &V, i: u32) -> V {
    let mut y = V::new();
    for (&m, &c) in v {
        for j in each(m) {
            let k = if i == 4 {
                if j & 16 == 0 {
                    continue;
                };
                j - 16
            } else {
                if j >> i & 3 != 1 {
                    continue;
                };
                j + (1 << i)
            };
            if m >> k & 1 != 0 {
                continue;
            }
            let r = m ^ (1 << j);
            *y.entry(r | (1 << k)).or_default() += c * sign(r, j) * sign(r, k)
        }
    }
    red(&mut y);
    y
}
fn exhaustive(a: C, b: C, xx: &[Word]) {
    let h = hw(6, L);
    let mut start = h[0].clone();
    ax(&mut start, a, &h[1], b);
    let mut stack = vec![start];
    let mut piv = BTreeMap::<Word, V>::new();
    let mut live = xx.to_vec();
    while let Some(v) = stack.pop() {
        let mut row = v.clone();
        while let Some((&j, &c)) = row.first_key_value() {
            if let Some(p) = piv.get(&j) {
                ax(&mut row, p[&j], p, -c);
                row.retain(|_, n| {
                    *n %= 65521;
                    *n != 0
                });
            } else {
                assert_ne!(c % 65521, 0);
                piv.insert(j, row);
                live.retain(|&x| {
                    let mut z = V::new();
                    for (&m, &u) in &v {
                        let (y, r) = apply(m, convert(x));
                        if r != 0 {
                            *z.entry(y).or_default() += u * r;
                        }
                    }
                    if let Some((&y, &c)) = z.iter().find(|(_, c)| **c != 0) {
                        println!(
                            "line {a}:{b}, highest {x} rejected after {} vectors; y={y} value={c}",
                            piv.len()
                        );
                        false
                    } else {
                        true
                    }
                });
                if live.is_empty() {
                    return;
                }
                for i in 0..5 {
                    let y = lower(&v, i);
                    if !y.is_empty() {
                        stack.push(y)
                    }
                }
                break;
            }
        }
    }
    assert_eq!(piv.len() as C, dim(L));
    println!(
        "line {a}:{b}, tested {} vectors, exact survivors {live:?}",
        piv.len()
    );
}
