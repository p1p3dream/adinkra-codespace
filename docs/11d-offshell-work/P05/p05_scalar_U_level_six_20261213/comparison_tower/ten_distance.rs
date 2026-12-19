mod x {
    include!("ten_sparse.rs");
    type V = [i64; 4];
    fn dist(x: V, y: V) -> i64 {
        x.iter().zip(y).map(|(i, j)| (i - j).abs()).sum::<i64>() / 2
    }
    fn channels(w: V) -> Set<V> {
        (0..16)
            .map(|m| std::array::from_fn(|i| w[i] - 1 + 2 * ((m >> i) & 1)))
            .filter(|p: &V| p[3] >= 0 && p.windows(2).all(|z| z[0] >= z[1]))
            .collect()
    }
    pub fn run() {
        let a = data();
        assert!(include_str!("ten_48_pair.log").contains("pair upper 209"));
        let mut pending = Set::new();
        let mut cuts = 0;
        for k in include_str!("ten_car_faces.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            if ![48, 49, 30].contains(&k[0]) {
                assert!(pending.insert(k.clone()));
                println!("pending {k:?}");
                continue;
            }
            let ray = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|l| l.starts_with(&format!("list {k:?} ")))
                    .unwrap(),
            );
            assert_eq!(ray.len() % 7, 0);
            let (h, u, w, allowed, start) = match k[0] {
                49 => (14, [4, 2, 2, 0], [0; 4], [3, 3, 3, 1], [5, 1, 1, 1]),
                48 => (14, [4, 2, 0, 0], [2, 2, 0, 0], [5, 1, 1, 1], [5, 3, 1, 1]),
                30 => (13, [3, 3, 3, 1], [3, 3, 1, 1], [4, 4, 2, 2], [2, 2, 2, 0]),
                _ => unreachable!(),
            };
            let cu = channels(u);
            let cw = if k[0] == 49 { Set::new() } else { channels(w) };
            if k[0] != 48 {
                assert!(cu.contains(&allowed) && cu.contains(&start));
                assert_eq!(dist(start, allowed), 3);
            }
            let mut good = 0;
            let mut loopbad = 0;
            for r in ray[7..].chunks_exact(7) {
                let m = |w: W| {
                    k.iter()
                        .zip(r)
                        .map(|(&i, &x)| x * a.rows[&w][i as usize])
                        .sum::<i64>()
                };
                let layer = |y: V| m([h - 1, y[0], y[1], y[2], y[3]]);
                let (t, g) = (
                    r[0],
                    match k[0] {
                        30 => r[1] - r[0],
                        48 => r[2] - r[0],
                        _ => 0,
                    },
                );
                assert!(g >= 0);
                for (v, _) in &a.rows {
                    if v[0] >= h {
                        let mut b = 0;
                        if v[0] == h && v[1..] == u {
                            b += t
                        }
                        if v[0] == h && v[1..] == w {
                            b += g
                        }
                        assert_eq!(m(*v), b);
                    }
                }
                if k[0] == 30 {
                    let gap = layer([2; 4]) - t - g;
                    assert!(gap <= 0);
                    if gap < 0 {
                        loopbad += 1;
                        continue;
                    }
                }
                for v in &cu {
                    if *v == allowed || k[0] == 48 && *v == [3, 1, 1, 1] {
                        continue;
                    }
                    assert_eq!(
                        layer(*v),
                        t + if cw.contains(v) { g } else { 0 },
                        "{k:?} {v:?}"
                    );
                }
                good += 1;
            }
            assert!(good > 0);
            if k[0] == 30 {
                let chain = [
                    [4, 4, 2, 0],
                    [4, 2, 2, 0],
                    [2, 2, 2, 0],
                    [2, 2, 2, 2],
                    [4, 2, 2, 2],
                ];
                assert!(chain.iter().all(|v| cu.contains(v) && cw.contains(v)));
                assert!(chain.windows(2).all(|x| dist(x[0], x[1]) == 1));
                assert_eq!(cu.len(), chain.len() + 3);
                assert!(!cw.contains(&[4, 4, 4, 0]) && !cw.contains(&[4, 4, 4, 2]));
            }
            if k[0] == 48 {
                assert_eq!(cu.len(), 4);
                assert!(cw.contains(&[3, 3, 1, 1]) && !cw.contains(&[5, 3, 1, 1]));
                assert!(576 - 231 > 209);
            }
            println!("cut {k:?} rays {good} strict loop deficits {loopbad} U {cu:?}");
            cuts += 1;
        }
        assert_eq!((pending.len(), cuts), (3, 3));
        println!("pending count {}", pending.len());
    }
}
fn main() {
    x::run()
}
