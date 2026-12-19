// A shared integral section in the original, unscaled 32-theta frame.
use std::collections::BTreeMap as M;
type W = [u8; 5];
type F = M<W, i128>;
fn sign(i: u32) -> i128 {
    1 - 2 * (i.count_ones() as i128 % 2)
}
fn letter(m: u32, i: u8) -> Vec<(u32, u8, i128)> {
    let mut v = vec![];
    for (j, d, x) in [(i, 0, 1), (31 - i, 1, -sign((i & 10) as u32))] {
        let b = 1 << j;
        if (m & b == 0) == (d == 1) {
            v.push((m ^ b, d, x * sign(m & (b - 1))))
        }
    }
    v
}
fn raise(mut k: W, path: &[u8], seed: &F) -> i128 {
    k[1..].sort();
    let Some((&j, rest)) = path.split_last() else {
        return seed.get(&k).copied().unwrap_or(0);
    };
    let mut s = 0;
    for i in 0..5 {
        if k[i] >> j & 3 == 2 || j == 4 && k[i] < 16 {
            let mut t = k;
            t[i] ^= if j == 4 { 16 } else { 3 << j };
            s += raise(t, rest, seed);
        }
    }
    s
}
fn main() {
    let low = [3, 5, 6, 9, 10, 12];
    let filled = (0..32u8)
        .filter(|k| (k & 15).count_ones() > 2)
        .fold(0u32, |m, i| m | (1 << i));
    let m = low.iter().fold(filled, |m, &a| m | (1 << (31 - a)));
    assert_eq!(m.count_ones(), 16);
    for a in low {
        assert!(letter(m, a).is_empty());
        let mut s = 0;
        for (n, d, v) in letter(m, 31 - a) {
            for (r, e, w) in letter(n, a) {
                assert_eq!((r, d + e), (m, 1));
                s += v * w
            }
        }
        assert_eq!(s, -2 * sign((a & 10) as u32));
    }
    println!("theta {m:08x}, cubic 31^3: six low annihilators; occupancy Fock=0, ordered p_a=6");
    for (dim, word, expected) in [
        (4224, &[][..], [-4320, 0]),
        (36960, &[0, 1, 2, 3, 4][..], [-1320, 0]),
    ] {
        let mut got = [0; 2];
        for a in 0..2 {
            let mut f = F::new();
            for l in std::fs::read_to_string(format!("row{dim}_{a}.tsv"))
                .unwrap()
                .lines()
            {
                let t = l
                    .split_whitespace()
                    .map(|x| x.parse::<i128>().unwrap())
                    .collect::<Vec<_>>();
                f.insert(std::array::from_fn(|j| t[j] as u8), t[5]);
            }
            let mut out = M::new();
            for i in 0..32 {
                for j in 0..32 {
                    let c = raise([i, j, 31, 31, 31], word, &f);
                    if c == 0 {
                        continue;
                    }
                    for (n, d, x) in letter(m, j) {
                        for (r, e, y) in letter(n, i) {
                            *out.entry((r, d + e)).or_insert(0) += x * y * c;
                        }
                    }
                }
            }
            got[a] = out.remove(&(m, 1)).unwrap_or(0);
            assert!(out.values().all(|&x| x == 0));
        }
        println!(
            "type {dim} word {word:?}: t coefficient {got:?}, other outputs zero on this word"
        );
        assert_eq!(got, expected);
        if dim == 4224 {
            assert_ne!(got[0] + 8 * got[1], 0);
        }
    }
}
