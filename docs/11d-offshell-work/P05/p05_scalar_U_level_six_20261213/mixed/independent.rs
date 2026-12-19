// Independent enumeration of the massive highest vectors via weight upper ideals;
// use actual evaluation on each pair of complementary slices for the depth claim.
use std::collections::{BTreeMap as Map, BTreeSet as Set};
type W = [i32; 5];
fn dim(x: W) -> usize {
    fn p(x: W) -> i128 {
        let mut n = 1;
        for i in 0..5 {
            let a = x[i] + 8 - 2 * i as i32;
            for j in 0..i {
                let b = x[j] + 8 - 2 * j as i32;
                n *= (b * b - a * a) as i128
            }
        }
        n
    }
    assert_eq!(p(x) % p([0; 5]), 0);
    (p(x) / p([0; 5])) as usize
}
fn main() {
    let osc: Vec<_> = (0..32u32).filter(|s| s.count_ones() % 2 == 0).collect();
    let mut types = Map::<W, Vec<usize>>::new();
    let mut total = 0;
    'words: for m in 0..65536u32 {
        let mut w = [0; 5];
        for (i, &s) in osc.iter().enumerate() {
            if m >> i & 1 == 0 {
                continue;
            }
            for d in 0..5 {
                w[d] += 2 * ((s >> d) & 1) as i32 - 1;
                let t = if d == 4 && s < 8 {
                    s + 24
                } else if d < 4 && s >> d & 3 == 2 {
                    s - (1 << d)
                } else {
                    continue;
                };
                if m >> osc.iter().position(|&k| k == t).unwrap() & 1 == 0 {
                    continue 'words;
                }
            }
        }
        w[4] = w[4].abs();
        total += dim(w);
        types.entry(w).or_default().push(m.count_ones() as usize);
    }
    assert_eq!((total, types.len()), (65536, 15));
    let mut entry = vec![];
    let mut maxdepth = Map::new();
    for (w, mut layers) in types {
        layers.sort();
        let j = layers[0];
        assert!(layers.iter().all(|&x| x == j || x == 16 - j));
        let mut targets = Set::new();
        for a in (w[1]..=w[0]).step_by(2) {
            for b in (w[2]..=w[1]).step_by(2) {
                for c in (w[3]..=w[2]).step_by(2) {
                    for d in (w[4]..=w[3]).step_by(2) {
                        match [a, b, c, d] {
                            [4, 0, 0, 0] => {
                                targets.insert(44);
                            }
                            [2, 2, 2, 0] => {
                                targets.insert(84);
                            }
                            [3, 1, 1, 1] => {
                                targets.insert(128);
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        let capacity = if w[4] == 0 { layers.len() } else { 1 };
        let unit = dim(w) * layers.len() / capacity;
        let d = j + usize::from(j < 8);
        if !targets.is_empty() {
            assert!(2 * w[0] as usize > d);
            println!(
                "w={w:?} dim {} matches {targets:?} minimum combined length {} exceeds {d}",
                dim(w),
                2 * w[0]
            );
        }
        entry.push((j, w[0] as usize, unit, capacity, !targets.is_empty()));
        // A centered delta at a pair of complementary points is obtained by the j-element
        // incidence indicator on the j-negative slice and complement symmetrization.
        maxdepth.insert(j, d);
    }
    let bin: Vec<usize> = (0..=16)
        .map(|k| (0..65536u32).filter(|m| m.count_ones() == k).count())
        .collect();
    let mut counts = [0; 4];
    let mut by_slice = vec![];
    for mask in 0..512usize {
        let mut lengths = [0; 17];
        let mut cumulative = 0;
        for i in (0..=8).rev() {
            if mask >> i & 1 != 0 {
                cumulative += if i == 8 { 1 } else { 2 }
            }
            for d in i..i + cumulative {
                lengths[d] += bin[i] - if i > 0 { bin[i - 1] } else { 0 };
            }
        }
        let full: usize = (0..=16)
            .filter(|&i| mask >> i.min(16 - i) & 1 == 1)
            .map(|i| bin[i])
            .sum();
        assert_eq!(full, lengths.iter().sum::<usize>());
        let d = lengths.iter().rposition(|&x| x > 0).unwrap_or(0);
        if mask.count_ones() == 1 {
            assert_eq!(d, maxdepth[&(mask.trailing_zeros() as usize)])
        }
        let cut = (0..=d + 1)
            .map(|j| bin[..j].iter().sum::<usize>() + bin[..d + 1 - j].iter().sum::<usize>())
            .min()
            .unwrap();
        by_slice.push((d, cut));
    }
    let mut q = vec![(0, 0, 0, false)];
    for (j, w, unit, cap, match_) in entry {
        for (mask, s, dim, m) in q.clone() {
            for k in 1..=cap {
                q.push((mask | 1usize << j, s.max(w), dim + k * unit, m || match_));
            }
        }
    }
    for (mask, s, dim, m) in q {
        if dim == 0 {
            continue;
        }
        let (d, c) = by_slice[mask];
        counts[0] += 1;
        if !m {
            continue;
        }
        counts[1] += 1;
        if 2 * s > d {
            continue;
        }
        counts[2] += 1;
        if dim <= c {
            counts[3] += 1
        }
    }
    println!("Harmonic strings on all 512 supports, cuts minimized directly: {counts:?}");
    assert_eq!(counts, [165887, 165696, 35422, 16750]);
}
