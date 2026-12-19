mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut pending = Set::new();
        let mut cuts = Set::new();
        for k in include_str!("ten_77_ledger.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
        {
            let mixed = k.starts_with(&[45, 44, 43]);
            if !(mixed || k.starts_with(&[45, 44, 42]) || k.starts_with(&[107, 106])) {
                assert!(pending.insert(k.clone()));
                println!("pending {k:?}");
                continue;
            }
            let h = if k[0] == 107 { 16 } else { 14 };
            let rows = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {k:?} ")))
                    .unwrap(),
            );
            assert_eq!(rows.len() % 7, 0);
            assert!(rows.len() > 7);
            for r in rows[7..].chunks_exact(7) {
                let mass = |p: &Row| {
                    k.iter()
                        .zip(r)
                        .map(|(&i, &y)| y * p[i as usize])
                        .sum::<i64>()
                };
                let m = |w: W| mass(&a.rows[&w]);
                let t = r[0];
                let g = if mixed { r[2] } else { 0 };
                let d = if k[2] == 42 { r[2] } else { 0 };
                for (w, b) in &a.rows {
                    if w[0] < h - 1 {
                        continue;
                    }
                    if w[0] == h - 1 && matches!(&w[1..], [1, 1, 1, 1] | [3, 1, 1, 1]) {
                        continue;
                    }
                    let q = match (w[0] - h, &w[1..]) {
                        (0, [2, 2, 2, 0]) => t,
                        (0, [2, 2, 0, 0]) => g,
                        (0, [0, 0, 0, 0]) => d,
                        (-1, [3, 3, 1, 1]) => t + g,
                        (-1, [3, 3, 3, 1]) => t,
                        _ => 0,
                    };
                    assert_eq!(mass(b), q, "{k:?} {w:?} {r:?}");
                }
                if !mixed {
                    let z = m([h - 1, 3, 1, 1, 1]);
                    let cap = m([h - 2, 4, 0, 0, 0]) + m([h - 2, 4, 2, 0, 0]);
                    assert_eq!(cap, 2 * z);
                    let req = 2 * t + 2 * (z - 2 * t) + t + 2 * t;
                    assert_eq!(req - cap, t);
                }
            }
            assert!(cuts.insert(k.clone()));
            println!(
                "cut {k:?} {} rays {}",
                rows.len() / 7 - 1,
                if mixed { "marked G2" } else { "hook deficit t" }
            );
        }
        assert_eq!((cuts.len(), pending.len()), (4, 6));
        println!("pending count {}", pending.len());
    }
}
fn main() {
    x::run()
}
