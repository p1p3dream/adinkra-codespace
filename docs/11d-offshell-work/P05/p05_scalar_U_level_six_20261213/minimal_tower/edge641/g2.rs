#![allow(dead_code)]
include!("four.inc");
fn main() {
    let gs = gamma();
    let stab: Vec<_> = group(&gs).into_iter().filter(|&g| im(g, 0) == 0).collect();
    let keys = (0..16)
        .map(|j| (weight(&stab, 0, j), j))
        .collect::<Fmap<_, _>>();
    assert_eq!(keys.len(), 16);
    for (k, b) in [(4, 5),(4, 6),(4, 7)] {
        for target in 0..16 {
            let words = (0u32..65536)
                .filter(|x| x & ((1 << b) - 1) == 0 && x.count_ones() == k)
                .collect::<Vec<_>>();
            let mut pos = vec![0; 65536];
            let slot = words
                .iter()
                .enumerate()
                .map(|(i, &m)| {
                    pos[m as usize] = i;
                    keys[&(weight(&stab, m, target))]
                })
                .collect::<Vec<_>>();
            let p = 65521;
            let mut piv = vec![None::<Vec<(usize, i64)>>; words.len()];
            let mut count = 0;
            let mut nr = 0;
            for n in (0u32..65536).filter(|x| x & ((1 << b) - 1) == 0 && x.count_ones() == k - 1) {
                for m in (0u32..512).filter(|x| x.count_ones() == 2) {
                    let g = prod(&gs, m);
                    let mut v = Form::new();
                    for j in 0..16 {
                        let i = im(g, j);
                        if i < b || n >> i & 1 != 0 {
                            continue;
                        }
                        let r = pos[(n | (1 << i)) as usize];
                        if j == slot[r] {
                            v.insert(r as u32, sg(g, j) * sign(n, i));
                        }
                    }
                    if v.is_empty() {
                        continue;
                    }
                    nr += 1;
                    while let Some((i, z)) = v.pop_first() {
                        let z = z % p;
                        if z == 0 {
                            continue;
                        }
                        if let Some(r) = &piv[i as usize] {
                            for &(j, x) in r {
                                *v.entry(j as u32).or_default() -= z * x;
                            }
                        } else {
                            let mut a = 1;
                            let mut b = z;
                            let mut e = p - 2;
                            while e > 0 {
                                if e % 2 == 1 {
                                    a = a * b % p;
                                }
                                b = b * b % p;
                                e /= 2;
                            }
                            assert_eq!((z * a).rem_euclid(p), 1);
                            piv[i as usize] = Some(
                                v.into_iter()
                                    .filter(|(_, x)| x % p != 0)
                                    .map(|(j, x)| (j as usize, x % p * a % p))
                                    .collect(),
                            );
                            count += 1;
                            break;
                        }
                    }
                }
            }
            println!(
                "k={k} rows={nr}, rank {count}/{}, loss scaled={}",
                words.len(),
                (words.len() - count) * 16
            );
        }
    }
}
