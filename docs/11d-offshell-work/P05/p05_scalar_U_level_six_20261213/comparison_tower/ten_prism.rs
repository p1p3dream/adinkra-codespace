mod test {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut total = 0;
        for l in include_str!("ten_tilt.log")
            .lines()
            .filter(|l| l.starts_with("cert "))
        {
            let k = nums(l.split_once(']').unwrap().0)
                .into_iter()
                .map(|x| x as usize)
                .collect::<Vec<_>>();
            assert_eq!(k.len(), 7);
            let base = [8, 8, 6, 2, 0];
            let high = [8, 8, 6, 4, 0];
            let mut row = [0; 7];
            let mut tops = vec![];
            for (&w, c) in &a.rows {
                if !k.iter().any(|&j| c[j] != 0) {
                    continue;
                }
                let h = w[0] + w[1] + w[2];
                assert!(h <= 23);
                if h == 23 {
                    tops.push(w);
                }
            }
            for i in 0..7 {
                let j = k[i];
                row[i] = a.rows[&base][j] + a.rows[&high][j];
                for &x in &[[9, 7, 7, 3, 1], [9, 9, 5, 3, 1]] {
                    if let Some(c) = a.rows.get(&x) {
                        row[i] -= 2 * c[j]
                    }
                }
            }
            println!("id {k:?} tops {tops:?} surplus {row:?}");
            total += 1;
        }
        assert_eq!(total, 3);
    }
}
fn main() {
    test::run()
}
