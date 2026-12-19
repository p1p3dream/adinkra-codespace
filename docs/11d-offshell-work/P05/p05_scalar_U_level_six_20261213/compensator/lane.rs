#![allow(dead_code)]
mod data {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_null_117/spin.rs");
    fn tensor(a: &Ch, b: &Ch) -> Ch {
        let mut c = Ch::new();
        for (&u, &m) in a {
            for (&v, &n) in b {
                put(&mut c, add(u, v), n * m)
            }
        }
        c
    }
    fn take(a: &mut Ch, b: &Ch, k: i64) {
        for (&u, &x) in b {
            put(a, u, k * x)
        }
    }
    fn branch(w: &[i32]) -> Ch {
        let mut c = Ch::new();
        for i in (w[1]..=w[0]).step_by(2) {
            for j in (w[2]..=w[1]).step_by(2) {
                for k in (w[3]..=w[2]).step_by(2) {
                    for l in (w[4]..=w[3]).step_by(2) {
                        put(&mut c, [i, j, k, l], if w[4] == 0 { 1 } else { 2 });
                    }
                }
            }
        }
        c
    }
    pub fn run() {
        let vec9: Vec<W> = (0..9)
            .map(|i| {
                std::array::from_fn(|j| {
                    if i / 2 == j {
                        2 - 4 * (i % 2) as i32
                    } else {
                        0
                    }
                })
            })
            .collect();
        let l: Vec<W> = (0..16)
            .map(|i| std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1)))
            .collect();
        let v = exterior(&vec9, 1);
        let mut d44 = tensor(&v, &v);
        take(&mut d44, &exterior(&vec9, 2), -1);
        put(&mut d44, [0; 4], -1);
        let d84 = exterior(&vec9, 3);
        let mut d128 = tensor(&v, &exterior(&l, 1));
        take(&mut d128, &exterior(&l, 1), -1);
        let blocks = [d44, d84, d128];
        let c: Vec<_> = blocks
            .iter()
            .map(|a| blocks.iter().map(|b| hw(tensor(a, b))).collect::<Vec<_>>())
            .collect();
        let mut all = Ch::new();
        for a in &c {
            for b in a {
                take(&mut all, b, 1)
            }
        }
        let entries: Vec<_> = include_str!("../mixed/sieve.log")
            .lines()
            .filter(|l| l.starts_with("weights"))
            .map(|l| {
                l.split(|c: char| !c.is_ascii_digit())
                    .filter_map(|t| t.parse::<i32>().ok())
                    .collect::<Vec<_>>()
            })
            .collect();
        let tables = entries.iter().map(|w| branch(w)).collect::<Vec<_>>();
        let mut complete = Ch::new();
        for (w, b) in entries.iter().zip(&tables) {
            take(&mut complete, b, if w[4] == 0 && w[5] != 8 { 2 } else { 1 })
        }
        assert_eq!(complete, all);
        let mut cuts = Map::new();
        for line in include_str!("one_side.log")
            .lines()
            .filter(|l| l.starts_with("pass "))
        {
            let z = line
                .split(|c: char| !c.is_ascii_digit())
                .filter_map(|x| x.parse::<i64>().ok())
                .collect::<Vec<_>>();
            let mut n = Ch::new();
            let mut levels = [false; 9];
            let mut h = 0;
            for i in 0..15 {
                if z[i + 1] != 0 {
                    let w = &entries[i];
                    levels[w[5] as usize] = true;
                    h = h.max(w[0]);
                    take(&mut n, &tables[i], z[i + 1]);
                }
            }
            let f = (0..=8)
                .map(|i| i + (i..=16 - i).filter(|&j| !levels[j.min(16 - j)]).count())
                .min()
                .unwrap();
            if h as usize + f > 8 {
                continue;
            }
            let mut tests = vec![];
            for (i, dim) in [44, 84, 128].iter().enumerate() {
                let mut rem = Ch::new();
                for j in 0..3 {
                    for k in 0..3 {
                        if j != i && k != i {
                            take(&mut rem, &c[j][k], 1)
                        }
                    }
                }
                if all.iter().all(|(w, m)| {
                    *m <= rem.get(w).copied().unwrap_or(0) + n.get(w).copied().unwrap_or(0)
                }) {
                    tests.push(*dim);
                }
            }
            if h == 8 && !tests.is_empty() {
                println!(
                    "{tests:?} {} {:?}",
                    z[0],
                    (0..15)
                        .filter(|&i| z[i + 1]
                            < (if entries[i][4] == 0 && entries[i][5] != 8 {
                                2
                            } else {
                                1
                            }))
                        .collect::<Vec<_>>()
                );
            }
            *cuts.entry((h, f, tests)).or_insert(0) += 1;
        }
        for (k, n) in cuts {
            println!("{k:?}: {n}");
        }
    }
}
fn main() {
    data::run()
}
