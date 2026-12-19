// Import the locked character routines, not the earlier experiment.
#[allow(dead_code)]
mod ch {
    include!("../scalar_null_117/spin.rs");
    pub fn run() {
        let l: Vec<W> = (0..16)
            .map(|i| std::array::from_fn(|j| 1 - 2 * (i >> j & 1)))
            .collect();
        let mut halves = [Ch::new(), Ch::new()];
        for m in 0u32..256 {
            let mut w = [0; 4];
            for i in 0..8 {
                w = if m >> i & 1 == 0 {
                    add(w, l[2 * i])
                } else {
                    sub(w, l[2 * i])
                };
            }
            assert!(w.iter().all(|x| x % 2 == 0));
            put(
                &mut halves[m.count_ones() as usize % 2],
                w.map(|x| x / 2),
                1,
            );
        }
        let bos = Ch::from([([4, 0, 0, 0], 1), ([2, 2, 2, 0], 1)]);
        if hw(halves[0].clone()) != bos {
            halves.swap(0, 1);
        }
        assert_eq!(hw(halves[0].clone()), bos);
        assert_eq!(hw(halves[1].clone()), Ch::from([([3, 1, 1, 1], 1)]));
        let mut hits = [[0i64; 2]; 4];
        for j in 0..=3 {
            let c = exterior(&l, j);
            let t = hw(c.clone());
            for q in 0..2 {
                let a = &halves[q];
                let s = hw(a.clone());
                let n = inv(a, &c);
                assert_eq!(
                    n,
                    t.iter()
                        .map(|(w, m)| m * s.get(w).unwrap_or(&0))
                        .sum::<i64>()
                );
                hits[j][q ^ (j & 1)] = n;
            }
        }
        assert_eq!(hits, [[0, 0], [0, 0], [1, 0], [1, 0]]);
        let diff =
            |i: usize, j: usize| -> [i64; 2] { std::array::from_fn(|q| hits[i][q] - hits[j][q]) };
        let soc = diff(2, 1);
        assert_eq!(soc, [1, 0]);
        let all = [hits[0], hits[1], hits[2], hits[3], diff(3, 0), soc];
        assert_eq!(
            all.iter().map(|x| x[0]).sum::<i64>(),
            2 * (hits[2][0] + hits[3][0])
        );
        println!("even/odd matches by source degree {hits:?}; joint layers {all:?}");
        println!(
            "socle matches {soc:?} via even h^3; using layer parity instead reverses the wave"
        );
    }
}
fn main() {
    ch::run();
}
