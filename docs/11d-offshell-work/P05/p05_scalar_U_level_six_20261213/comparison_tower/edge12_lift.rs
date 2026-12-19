include!("edge12_library.rs");
fn main() {
    let mut b = vec![Row::new(); 12 * 4096];
    let mut count = 0;
    for a in 0..3 {
        for m in 0usize..4096 {
            let mut v = Row::new();
            for i in 0..6 {
                for j in 0..=1 {
                    if j > a || a - j > 1 {
                        continue;
                    }
                    let bit = 1 << (i + 6 * j);
                    if m & bit != 0 {
                        v.insert(
                            4096 * (2 * i + (a - j)) + (m ^ bit),
                            if (m & (bit - 1)).count_ones() % 2 == 0 {
                                1
                            } else {
                                -1
                            },
                        );
                    }
                }
            }
            add(&mut b, v);
        }
    }
    for i in &b {
        if !i.is_empty() {
            count += 1
        }
    }
    println!("B(0) rank at least {count}");
    assert_eq!(count, 11904);
    for s in 0..=7 {
        for mask in 0usize..64 {
            let mut w = Row::from([(0usize, 1)]);
            for i in (0..6).rev() {
                if mask & (1 << i) != 0 {
                    let mut next = Row::new();
                    for (&k, &n) in &w {
                        for j in 0..2 {
                            let bit = 1 << (i + 6 * j);
                            let coeff = n
                                * (if j == 0 { -s } else { 1 })
                                * (if (k & (bit - 1)).count_ones() % 2 == 0 {
                                    1
                                } else {
                                    -1
                                });
                            if coeff != 0 {
                                next.insert(k | bit, coeff);
                            }
                        }
                    }
                    w = next;
                }
            }
            let mut v = Row::new();
            for i in 0..6 {
                for (&k, &n) in &w {
                    let bit = 1 << i;
                    if k & bit != 0 {
                        continue;
                    }
                    for a in 0..2 {
                        let coeff = n
                            * (if a == 0 { 1 } else { s })
                            * (if (k & (bit - 1)).count_ones() % 2 == 0 {
                                1
                            } else {
                                -1
                            });
                        if coeff % P != 0 {
                            v.insert(4096 * (2 * i + a) + (k | bit), coeff);
                        }
                    }
                }
            }
            add(&mut b, v);
        }
        count = b.iter().filter(|r| !r.is_empty()).count();
        println!("through w=(1,{s}): {count}");
    }
    assert_eq!(count, 12160);
}
