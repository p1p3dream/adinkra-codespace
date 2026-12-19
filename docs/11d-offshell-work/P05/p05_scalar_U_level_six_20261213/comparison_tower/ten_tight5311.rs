mod x {
    include!("ten_sparse.rs");
    fn feeds(w: &[i64], v: &[i64]) -> bool {
        w.iter().zip(v).all(|(a, b)| (a - b).abs() == 1)
    }
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        let mut cut = 0;
        let nodes: Vec<_> = (0..16)
            .map(|i| std::array::from_fn::<_, 4, _>(|j| [5, 3, 1, 1][j] + 2 * ((i >> j) & 1) - 1))
            .filter(|v| v.windows(2).all(|p| p[0] >= p[1]))
            .collect();
        assert_eq!(nodes.len(), 12);
        for s in include_str!("ten_levi_spare.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let k = nums(s);
            assert!(seen.insert(k.clone()));
            if k[0] != 83 {
                println!("{s}");
                continue;
            }
            let mut tops = Set::new();
            for &i in &k {
                for (w, r) in &a.rows {
                    if r[i as usize] != 0 && w[0] >= 15 {
                        assert_eq!(w[0], 15);
                        tops.insert(w[1..].to_vec());
                    }
                }
            }
            for &i in &k {
                let c = |w| a.rows.get(&w).map_or(0, |r| r[i as usize]);
                assert_eq!(c([15, 5, 3, 1, 1]), i64::from(i == 83));
                for v in &nodes {
                    let p: i64 = tops
                        .iter()
                        .filter(|w| feeds(w, v))
                        .map(|w| c([15, w[0], w[1], w[2], w[3]]))
                        .sum();
                    let u = c([14, v[0], v[1], v[2], v[3]]);
                    assert_eq!(u, p, "node {v:?} col {i}");
                }
            }
            for v in &nodes {
                let f = |q: &[i64]| {
                    tops.iter()
                        .filter(|w| feeds(w, q))
                        .cloned()
                        .collect::<Vec<_>>()
                };
                let mut par = *v;
                if v[3] == 2 {
                    if v[0] == 4 {
                        par[0] = 6;
                    } else if v[1] == 2 {
                        par[1] = 4;
                    } else {
                        assert_eq!(f(v), vec![vec![5, 3, 1, 1]]);
                    }
                } else {
                    par[if v[2] == 0 { 2 } else { 3 }] = 2;
                    assert_eq!(f(v), f(&par));
                }
                assert!(nodes.contains(&par));
                if cut == 0 {
                    println!("{par:?} -> {v:?} {:?}", f(v));
                }
            }
            println!("tight {k:?} tops {tops:?}");
            cut += 1;
        }
        assert_eq!((seen.len(), cut), (28, 6));
        println!("28 - {cut} = 22");
    }
}
fn main() {
    x::run()
}
