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
        assert_eq!(tables[2].len(), 2);
        assert_eq!(tables[6].len(), 3);
        let grades: [Ch; 5] = std::array::from_fn(|k| hw(exterior(&l, 2 * k)));
        let choose = |j: usize, w: W| *c[j][j].get(&w).unwrap_or(&0);
        let first = [4, 0, 0, 0];
        let second = [4, 4, 0, 0];
        let middle = [4, 2, 0, 0];
        for w in [first, second, middle, [2, 2, 0, 0], [2, 2, 2, 0]] {
            let even = [choose(0, w), choose(1, w), *c[0][1].get(&w).unwrap_or(&0)];
            let x = grades.each_ref().map(|t| *t.get(&w).unwrap_or(&0));
            println!("{w:?}: End44, End84, cross {even:?}; grades 0,2,4,6,8 {x:?}");
            if w == first || w == second {
                assert!(tables[6].contains_key(&w));
                assert_eq!(even, [1, 1, 0]);
                assert_eq!(x, [0, 0, 1, 0, 1]);
            }
            if w == middle {
                assert!(tables[6].contains_key(&w));
                assert_eq!(even[..2], [0, 0]);
            }
            if w == [2, 2, 2, 0] {
                assert_eq!(even, [0, 1, 1]);
            }
        }
        fn c2(x: W) -> i32 {
            x.iter()
                .zip([7, 5, 3, 1])
                .map(|(&a, b)| a * (a + 2 * b))
                .sum::<i32>()
                / 4
        }
        let vec_index = vec9.iter().map(|w| w[0] * w[0]).sum::<i32>();
        let spin_index = l.iter().map(|w| w[0] * w[0]).sum::<i32>();
        assert_eq!(spin_index, 2 * vec_index);
        let ca = (0..8).map(|i| 1 + 4 * i).sum::<i32>() / 4;
        assert_eq!(ca, 30);
        let target = 2 * (ca - c2(first) / 2);
        assert_eq!(target, 42);
        for w in [first, second] {
            let diag = c2(w) / 2 + target;
            let tot = [4 * 12, 8 * 8];
            assert!(diag > tot[0] && diag < tot[1]);
            println!(
                "{w:?}: Casimir on End44 compressed {diag}; grade 4,8 weights {}/16 and {}/16",
                64 - diag,
                diag - 48
            );
        }
        let tests = include_str!("lane.log")
            .lines()
            .filter(|x| x.starts_with('['))
            .map(|x| x.split_once("] ").unwrap().1)
            .collect::<Vec<_>>();
        let left = tests
            .iter()
            .filter(|x| {
                !x.split_once('[')
                    .unwrap()
                    .1
                    .trim_end_matches(']')
                    .split(", ")
                    .any(|k| k == "2" || k == "6")
            })
            .collect::<Vec<_>>();
        assert_eq!(tests.len(), 13);
        assert_eq!(left, [&"65535 [0]"]);
        println!("12/13 weight-eight vectors excluded; residual {left:?}");
    }
}
fn main() {
    data::run()
}
