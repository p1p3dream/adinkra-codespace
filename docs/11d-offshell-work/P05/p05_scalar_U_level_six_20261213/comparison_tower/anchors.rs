// Compute the exact pure-intermediate coordinate lines, without using Casimir labels.
use std::collections::BTreeMap as Map;
fn main() {
    for (dim, ix, iy, bound, raw) in [(4224, 0, 28, 8, [-240, 30]), (36960, 1, 29, -1, [-30, -30])]
    {
        let mut data = Map::new();
        for a in 0..2 {
            for line in std::fs::read_to_string(format!("row{dim}_{a}.tsv"))
                .unwrap()
                .lines()
            {
                let t = line
                    .split_whitespace()
                    .map(|x| x.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let k: [i64; 5] = std::array::from_fn(|i| t[i]);
                data.entry(k).or_insert([0; 2])[a] = t[5];
            }
        }
        let x = data[&[ix, 31, 31, 31, 31]];
        assert_ne!(x[0], 0);
        assert_eq!(x[1], 0);
        let mut y = [0; 2];
        let mut bad = [0; 2];
        for (i, scale) in [(3, 1), (7, -1), (11, 1), (15, -1)] {
            let z = data
                .get(&[iy, i, 32 + 2 - i, 31, 31])
                .copied()
                .unwrap_or_default();
            for j in 0..2 {
                y[j] += scale * z[j];
                bad[j] += if i == 7 { z[j] } else { scale * z[j] };
            }
        }
        println!(
            "{dim}: x^4 read {x:?}, x^2 b read {y:?}, flipped {bad:?}, Cartan 1:{bound}, other 0:1"
        );
        assert_eq!(y, raw);
        assert_eq!(y[0] + bound * y[1], 0);
        assert_ne!(bad[0] + bound * bad[1], 0);
    }
}
