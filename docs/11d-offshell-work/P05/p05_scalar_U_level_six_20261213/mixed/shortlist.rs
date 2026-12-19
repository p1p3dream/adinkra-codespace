fn bin(n: usize, k: usize) -> u64 {
    if k > n {
        0
    } else {
        (1..=k).fold(1, |s, i| s * (n + 1 - i) as u64 / i as u64)
    }
}
fn main() {
    // (earliest degree, first doubled weight, package dimension, capacity)
    let a = [
        (0, 0, 1, 2),
        (1, 1, 32, 1),
        (2, 2, 120, 2),
        (3, 3, 1120, 1),
        (5, 3, 1344, 1),
        (4, 4, 2100, 1),
        (4, 4, 770, 2),
        (6, 4, 7392, 1),
        (8, 4, 4125, 1),
        (5, 5, 7392, 1),
        (7, 5, 17600, 1),
        (6, 6, 4312, 2),
        (8, 6, 8085, 1),
        (7, 7, 5280, 1),
        (8, 8, 660, 1),
    ];
    let mut hist = [0; 5];
    let mut tiny = Vec::new();
    let mut patterns = std::collections::BTreeMap::new();
    for mut n in 1..165888 {
        let index = n;
        let mut mask = 0;
        let mut w = 0usize;
        let mut dim = 0u64;
        let mut potential = false;
        for (i, &(j, s, c, k)) in a.iter().enumerate() {
            let t = n % (k + 1);
            n /= k + 1;
            if t == 0 {
                continue;
            }
            potential |= matches!(i, 2 | 3 | 6 | 9 | 11 | 12 | 13 | 14);
            mask |= 1usize << j;
            w = w.max(s);
            dim += c * t;
        }
        let d = (0..=8)
            .filter(|&i| mask >> i & 1 != 0)
            .map(|i| i + 2 * (mask >> i).count_ones() as usize - 1 - (mask >> 8))
            .max()
            .unwrap();
        let rank: u64 = (0..=d).map(|k| bin(16, k).min(bin(16, d - k))).sum();
        hist[0] += 1;
        if !potential {
            continue;
        }
        hist[1] += 1;
        if d < 2 * w {
            continue;
        }
        hist[2] += 1;
        if d.min(8) < 2 * w
            || (0..=d.min(8))
                .map(|k| bin(16, k).min(bin(16, d.min(8) - k)))
                .sum::<u64>()
                < dim
            || rank < dim
        {
            continue;
        }
        hist[3] += 1;
        println!("{index} {dim} {d} {w} {mask}");
        let ht = |i: usize| {
            if i < w {
                0
            } else {
                (0..=i).map(|j| bin(16, j)).sum::<u64>()
            }
        };
        assert_ne!(ht(d), 0);
        *patterns.entry((d, w)).or_insert(0) += 1;
        tiny.push((dim, mask, d, w));
    }
    tiny.sort();
    println!(
        "nonempty, potential, weight, size: {:?}; (d,w): {:?}",
        &hist[..4],
        patterns
    );
    println!("smallest {:?}", &tiny[..tiny.len().min(12)]);
}
