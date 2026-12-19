mod m {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut checked = Set::new();
        let mut hits = [0; 2];
        for k in include_str!("ten_corner_46.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
        {
            assert!(checked.insert(k.clone()));
            let mid = k[..5] == [44, 43, 42, 28, 27];
            let low = k[..6] == [44, 43, 42, 30, 29, 28] || k[..6] == [45, 44, 43, 30, 29, 28];
            if !mid && !low {
                println!("pending {k:?}");
                continue;
            }
            for &i in &k {
                let mut g = [0; 5];
                let mut v = [0; 5];
                for (&w, c) in &a.rows {
                    let x = c[i as usize];
                    if x == 0 || w[0] < 13 {
                        continue;
                    }
                    let j = 14 - w[0];
                    assert!(j == 0 || j == 1);
                    let h = w[1..].iter().filter(|&&s| s == j + 2).count();
                    for l in 0..4 {
                        assert_eq!(w[l + 1], j + 2 * i64::from(l < h))
                    }
                    if j == 0 {
                        g[h] += x
                    } else {
                        v[h] += x
                    }
                }
                if mid {
                    assert_eq!(g[2], i64::from(i == 44));
                    assert_eq!(g[3..], [0; 2]);
                    assert_eq!(v[2..], [g[2], 0, 0]);
                }
                if low {
                    assert_eq!(v[0] + v[1], 2 * g.iter().sum::<i64>() - g[0]);
                    assert_eq!(g[4], 0);
                    if k[0] == 44 {
                        assert_eq!(g[2], i64::from(i == 44));
                        assert_eq!(g[3], 0);
                    } else {
                        assert_eq!(g[0] + g[1], 0);
                        assert_eq!(g[2] - g[0], i64::from(i == 43));
                    }
                }
            }
            hits[usize::from(low)] += 1;
            println!("{} {k:?}", if mid { "short" } else { "split" });
        }
        assert_eq!(checked.len(), 71);
        assert_eq!(hits, [5, 2]);
        println!("5 short plus 2 split; 64 pending");
    }
}
fn main() {
    m::run()
}
