// Sweep the 2^8 complementary level selections, without scanning the full scalar.
fn c(n: usize, j: usize) -> usize {
    (0..j).fold(1, |z, i| z * (n - i) / (i + 1))
}
fn size(j: usize) -> usize {
    c(16, j) - if j == 0 { 0 } else { c(16, j - 1) }
}
fn layers(x: &[usize]) -> [usize; 17] {
    let mut g = [0; 17];
    for j in 0..=8 {
        let k = x.iter().filter(|&&s| s.min(16 - s) >= j).count();
        for i in 0..k {
            g[i + j] += size(j);
        }
    }
    assert_eq!(g.iter().sum::<usize>(), x.iter().map(|&s| c(16, s)).sum());
    g
}
fn main() {
    let mut outcomes = [0; 8];
    let mut waves = 0;
    let mut all = [0; 5];
    for a in 0..256usize {
        let mut y = vec![];
        for (bit, s) in [0, 1, 2, 4, 5, 6, 7, 8].into_iter().enumerate() {
            if (a >> bit) & 1 == 1 {
                y.push(s);
                if s != 8 {
                    y.push(16 - s);
                }
            }
        }
        let n = layers(&y);
        let mut x = y.clone();
        x.extend([3, 13]);
        let g = layers(&x);
        let mut delta = [0; 17];
        let d: [usize; 4] =
            std::array::from_fn(|j| j + y.iter().filter(|&&s| s.min(16 - s) >= j).count());
        for j in 0..=3 {
            if j > 0 {
                assert_eq!(d[j].abs_diff(d[j - 1]), 1);
            }
            delta[d[j]] += size(j);
            delta[d[j] + 1] += size(j);
        }
        assert_eq!(delta, std::array::from_fn(|i| g[i] - n[i]));
        assert_eq!(delta.iter().sum::<usize>(), 1120);
        let peaks: Vec<_> = (0..4)
            .filter(|&j| (j == 0 || d[j - 1] < d[j]) && (j == 3 || d[j + 1] < d[j]))
            .collect();
        let hits = [0, 0, 1, 1];
        let mult: i32 = peaks
            .iter()
            .map(|&j| hits[j] - if j == 0 { 0 } else { hits[j - 1] })
            .sum();
        assert_eq!(mult, (a & 6 == 4) as i32);
        let depth = d.iter().max().unwrap() - d.iter().min().unwrap() + 1;
        all[depth] += 1;
        if mult == 1 {
            waves += 1;
            assert!(depth <= 3);
        }
        if a < 8 {
            let soc: usize = peaks.iter().map(|&j| size(j)).sum();
            println!("mask {a:03b}: starts {d:?}, peaks {peaks:?}, socle/B {soc}, wave {mult}, max degree difference {depth}");
        }
        outcomes[a & 7] += 1;
    }
    assert_eq!(outcomes, [32; 8]);
    assert_eq!(waves, 64);
    println!(
        "256 selections: {waves} one-wave, {} no-wave; degree spreads {all:?}",
        256 - waves
    );
}
