mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen: Set<_> = include_str!("ten_scalar_spares.log")
            .lines()
            .filter(|x| x.starts_with("pending "))
            .map(nums)
            .collect();
        assert_eq!(seen.len(), 120);
        let mut both = [0, 0];
        for l in include_str!("ten_pair_sets.log").lines().take(120) {
            let k = nums(l.split_once(']').unwrap().0);
            assert!(seen.remove(&k));
            let p = k[0] == 78;
            let t = k[..5] == [28, 27, 18, 17, 14];
            if !(p || t) {
                println!("pending {k:?}");
                continue;
            }
            assert_eq!(p, l.starts_with("hook "));
            if t {
                assert!(l.ends_with("[2, 0, 1]"))
            }
            let m = if p { 15 } else { 13 };
            let mut nr = 0;
            for x in nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|u| u.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            )
            .chunks(7)
            {
                let mut top = M::new();
                let mut low = M::new();
                for (w, c) in &a.rows {
                    if w[0] < m - 1 {
                        continue;
                    }
                    let mass: i64 = k.iter().zip(x).map(|(&i, &d)| d * c[i as usize]).sum();
                    if mass == 0 {
                        continue;
                    }
                    assert!(mass > 0 && w[0] <= m);
                    (if w[0] == m { &mut top } else { &mut low }).insert(w[1..].to_vec(), mass);
                }
                let z = x[0];
                let b = x[1];
                assert_eq!(top.remove(&vec![3, 1, 1, 1]).unwrap_or(0), z);
                assert_eq!(top.remove(&vec![1; 4]).unwrap_or(0), b - z);
                assert!(top.is_empty());
                let g = |j: usize| {
                    let mut v = vec![0; 4];
                    v[..j].fill(2);
                    low.get(&v).copied().unwrap_or(0)
                };
                let h = |j: usize| {
                    let mut v = vec![0; 4];
                    v[..j].fill(2);
                    v[0] = 4;
                    low.get(&v).copied().unwrap_or(0)
                };
                assert_eq!((g(4), h(4), h(3)), (b, z, z));
                if p {
                    assert_eq!((g(1) + g(2), h(1) + h(2)), (2 * b, 2 * z));
                } else {
                    assert_eq!(g(3), b);
                }
                nr += 1;
            }
            assert!(nr > 0);
            both[usize::from(t)] += 1;
            println!("{} {k:?} verified {nr}", if p { "edge" } else { "short" });
        }
        assert!(seen.is_empty());
        assert_eq!(both, [7, 4]);
        println!("7 edge, 4 short; 109 pending");
    }
}
fn main() {
    f::run()
}
