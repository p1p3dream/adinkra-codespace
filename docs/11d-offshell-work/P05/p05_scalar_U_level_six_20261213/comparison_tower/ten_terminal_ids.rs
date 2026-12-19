mod ledger {
    include!("ten_sparse.rs");
    fn ids(file: &str, prefix: &str) -> Set<Vec<i64>> {
        let mut keys = Set::new();
        for l in std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .filter(|l| l.starts_with(prefix))
        {
            let k = nums(l.split_once(']').unwrap().0);
            assert!(k.len() == 7 && k.windows(2).all(|w| w[0] > w[1]) && k[0] < 166 && k[6] >= 0);
            assert!(keys.insert(k));
        }
        keys
    }
    pub fn run() {
        let mut last = Set::new();
        let words="seven_rank 13932 seven_aperture 9571 seven_extension 6620 seven_apply 1261 seven_crowns 1009 seven_child 657 seven_pf 549 seven_delta 503 seven_spare 411 seven_transfer 311 seven_form_tail 220 seven_hit 194 seven_signed 175 seven_peak 157 corner_check 141 tilt 138 scalar_spares 120 pair_sets 113 z_sets_check 109 dual_budget 100 four_price 86 four_check 85 corner_46 71 marked_form 64 levi_join 48 levi_cases 35 levi_spare 28 tight5311 22 d1_cert 21 h1_cap 20 h4_lists 17 g4_lists 14 third104 12 77_ledger 10 car_faces 6 distance 3".split_whitespace().collect::<Vec<_>>();
        for ab in words.chunks_exact(2) {
            let name = ab[0];
            let count = ab[1].parse::<usize>().unwrap();
            let next = ids(
                &format!("ten_{name}.log"),
                if last.is_empty() {
                    "list ["
                } else {
                    "pending ["
                },
            );
            assert_eq!(next.len(), count, "{name}");
            if !last.is_empty() {
                assert!(next.is_subset(&last), "{name}");
            }
            println!("{name} {count}");
            last = next;
            if name == "seven_extension" {
                let cuts = ids("ten_seven_dual.log", "[");
                assert!(cuts.is_subset(&last));
                last = &last - &cuts;
                assert_eq!(last.len(), 3465);
                println!("seven_dual {}", last.len());
            }
        }
        let a = data();
        for k in &last {
            let (h, typ) = match k[..] {
                [44, 43, 30, 29, 28, 27, 20] => (14, [2, 2, 0, 0]),
                [45, 44, 30, 29, 28, 27, 20] => (14, [2, 2, 2, 0]),
                [28, 27, 18, 17, 15, 14, 13] => (13, [3, 1, 1, 1]),
                _ => panic!(),
            };
            let line = std::fs::read_to_string("ten_seven_rank.log")
                .unwrap()
                .lines()
                .find(|l| l.starts_with(&format!("list {k:?} ")))
                .unwrap()
                .to_owned();
            let rays = nums(line.split_once(']').unwrap().1);
            assert!(!rays.is_empty() && rays.len() % 7 == 0);
            for r in rays.chunks_exact(7) {
                let mass = |w: W| {
                    k.iter()
                        .zip(r)
                        .map(|(&i, &c)| a.rows[&w][i as usize] * c)
                        .sum::<i64>()
                };
                assert_eq!(mass([h, typ[0], typ[1], typ[2], typ[3]]), r[0]);
                if h == 13 {
                    assert!(r[1] >= r[0]);
                    for w in [[12, 4, 2, 2, 0], [12, 4, 2, 2, 2], [12, 2, 2, 2, 2]] {
                        assert_eq!(mass(w), if w[1] == 2 { r[1] } else { r[0] });
                    }
                }
                for &w in a.rows.keys().filter(|w| w[0] >= h) {
                    let n = if w[0] == h && w[1..] == typ {
                        r[0]
                    } else if h == 13 && w == [13, 1, 1, 1, 1] {
                        r[1] - r[0]
                    } else {
                        0
                    };
                    assert_eq!(mass(w), n);
                }
            }
            println!(
                "terminal {k:?} rays {} height {h} type {typ:?}",
                rays.len() / 7
            );
        }
        println!("unassigned IDs 0; terminal cuts require the mathematical arguments");
    }
}
fn main() {
    ledger::run()
}
