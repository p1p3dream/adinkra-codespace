mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }
    pub fn run() {
        let a = data();
        for ids in [
            &[
                6, 13, 14, 14, 14, 15, 15, 17, 17, 17, 18, 18, 18, 19, 21, 27, 28, 28, 29,
            ][..],
            &[
                6, 12, 13, 14, 14, 14, 15, 17, 17, 17, 18, 18, 18, 19, 21, 27, 27, 28, 28, 29,
            ][..],
            &[
                0, 0, 0, 0, 2, 2, 6, 12, 12, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
            ][..],
        ] {
            println!("price {}", ids.iter().map(|&i| dim(a.keys[i])).sum::<i64>());
            let sum = |w: W| {
                a.rows[&w]
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| ids.contains(i))
                    .map(|(i, x)| x * ids.iter().filter(|&&j| j == i).count() as i64)
                    .sum::<i64>()
            };
            println!("{ids:?}");
            for (w, r) in &a.rows {
                if w[0] >= 11 && sum(*w) != 0 {
                    println!("{w:?} {}", sum(*w))
                }
            }
        }
    }
}
fn main() {
    audit::run()
}
