mod witness {
    include!("ten_sparse.rs");
    pub fn run() {
        let parse = |l: &str| nums(l.split_once(']').unwrap().0);
        let a = data();
        let mut ids: Set<_> = include_str!("ten_seven_signed.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(parse)
            .collect();
        let mut k = 0;
        for l in include_str!("ten_seven_peak.log").lines().take(175) {
            let x = parse(l);
            assert!(ids.remove(&x));
            if l.starts_with("pending ") {
                continue;
            }
            assert!(l.starts_with("cert "));
            let m = a.keys[x[0] as usize][0] + 8;
            assert!(m == 16 || m == 18);
            assert!(a.keys[x[3] as usize][0] < m - 9);
            let mut top = Set::new();
            for (&w, c) in &a.rows {
                if w[0] >= m && x.iter().any(|&i| c[i as usize] != 0) {
                    top.insert(w);
                }
            }
            assert_eq!(top, Set::from([[m, 0, 0, 0, 0], [m, 2, 0, 0, 0]]));
            for (i, &j) in x.iter().enumerate() {
                let val = |w: W| a.rows[&w][j as usize];
                assert_eq!(val([m, 2, 0, 0, 0]), i64::from(i == 0));
                assert_eq!(val([m - 1, 3, 1, 1, 1]), i64::from(i == 0));
            }
            k += 1;
        }
        assert!(ids.is_empty());
        assert_eq!(k, 18);
        println!("{k} exact column contradictions: Z availability=t, required>=2t; 157 pending");
    }
}
fn main() {
    witness::run()
}
