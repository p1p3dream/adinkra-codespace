mod audit {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut rows = M::<W, Vec<(usize, i64)>>::new();
        let key = nums(
            include_str!("ten_ra63778.log")
                .lines()
                .find(|l| l.starts_with("remaining h16 63758 "))
                .unwrap(),
        );
        let mut count = 0;
        for (i, l) in include_str!("ten_integer.log")
            .lines()
            .filter(|l| l.starts_with("even "))
            .enumerate()
        {
            let v = nums(l);
            assert_eq!(a.keys[i], label(&v));
            count += 1;
            let n = key[2..].iter().filter(|&&t| t == i as i64).count() as i64;
            for q in v[5..].chunks(6) {
                if n > 0 {
                    rows.entry(label(q)).or_default().push((i, n * q[5]));
                }
            }
        }
        assert_eq!(count, N);
        let mut defects = 0;
        for (w, terms) in rows {
            let r = a.rows.get(&w).copied().unwrap_or([0; N]);
            let val = key[2..].iter().map(|&i| r[i as usize]).sum::<i64>();
            let t = terms.iter().map(|p| p.1).sum::<i64>();
            if val == 0 && t != 0 {
                println!("zero count {w:?} terms {terms:?} trace {t}");
                defects += 1;
            }
        }
        assert_eq!(defects, 1);
        let residual = include_str!("ten_ra63778.log")
            .lines()
            .filter(|l| l.starts_with("remaining"))
            .count();
        assert_eq!(residual, 1);
    }
}
fn main() {
    audit::run()
}
