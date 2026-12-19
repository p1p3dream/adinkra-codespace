// Small A4 tensor supports and smooth-ray rank congruences.
use std::collections::BTreeMap;
type W = [i32; 5];
fn main() {
    let mut small = BTreeMap::new();
    for n in 0i64..81 {
        let w = std::array::from_fn::<_, 4, _>(|i| n / 3i64.pow(i as u32) % 3);
        let (mut a, mut b) = (1, 1);
        for i in 0..4 {
            for j in i + 1..=4 {
                let l = (j - i) as i64;
                a *= l + w[i..j].iter().sum::<i64>();
                b *= l;
            }
        }
        if a < 15 * b {
            assert!(w.iter().sum::<i64>() <= 1);
            let j = w.iter().position(|&x| x == 1).map_or(0, |i| i + 1);
            small.insert(j, (a / b) as usize);
        }
    }
    assert_eq!(
        small.values().copied().collect::<Vec<_>>(),
        [1, 5, 10, 10, 5]
    );
    let weights: Vec<Vec<W>> = (0..5)
        .map(|j| {
            (0u32..32)
                .filter(|m| m.count_ones() == j)
                .map(|m| std::array::from_fn(|i| ((m >> i) & 1) as i32))
                .collect()
        })
        .collect();
    let mut n = 0;
    for triple in 0u32..32 {
        if triple.count_ones() != 3 {
            continue;
        }
        let mut edges = vec![];
        for i in 0..5 {
            for j in 0..5 {
                if i != j && small[&i] + small[&j] > 14 {
                    continue;
                }
                let mut links = vec![];
                for (a, x) in weights[i].iter().enumerate() {
                    for (b, y) in weights[j].iter().enumerate() {
                        let z: W = std::array::from_fn(|k| y[k] - x[k]);
                        let low = *z.iter().min().unwrap();
                        let hi = *z.iter().max().unwrap();
                        if hi == low {
                            continue;
                        }
                        if (0..5).all(|k| z[k] == if triple >> k & 1 == 1 { low } else { hi }) {
                            links.push((a, b, hi - low));
                        }
                    }
                }
                if !links.is_empty() {
                    edges.push((i, j, links));
                }
            }
        }
        assert_eq!(
            edges
                .iter()
                .map(|(i, j, v)| (*i, *j, v.len()))
                .collect::<Vec<_>>(),
            [(0, 2, 1), (3, 0, 1), (4, 1, 2)]
        );
        for (_, _, v) in &edges {
            assert!(v.iter().all(|x| x.2 == 1));
        }
        let links = &edges[2].2;
        assert_ne!(links[0].0, links[1].0);
        assert_ne!(links[0].1, links[1].1);
        n += 1;
    }
    let mut survivors = vec![];
    for k in 1..=14usize {
        for f in 0..=k / 5 {
            for g in 0..=k / 5 {
                for b in 0..=k / 10 {
                    for c in 0..=k / 10 {
                        let Some(a) = k.checked_sub(5 * (f + g) + 10 * (b + c)) else {
                            continue;
                        };
                        for rank in 0..=2 {
                            if rank == 1 && a * (b + c) == 0 {
                                continue;
                            }
                            if rank == 2 && f * g == 0 {
                                continue;
                            }
                            let left = k - 2 * rank;
                            if left % 8 != 0 {
                                continue;
                            }
                            // At most 14 slots, so each nonempty smooth remainder is a single block.
                            // Restriction of 10 and dual to SL3 contains both fundamental types.
                            if f + 2 * b + c < left / 8 || g + b + 2 * c < left / 8 {
                                continue;
                            }
                            survivors.push((k, a, f, g, b, c, rank, left));
                        }
                    }
                }
            }
        }
    }
    assert_eq!(survivors, [(12, 2, 1, 1, 0, 0, 2, 8)]);
    println!("A4 dimensions {small:?}; {n} triples, order one: 1 -> 10 and 10* -> 1 (one slot), 5* -> 5 (doublet).");
    println!(
        "Sieve through 14 (size,1,5,5*,10,10*,rank,residue) {survivors:?}; K >= {}, M >= {}",
        12 * 64,
        12 * 64 - 78
    );
}
