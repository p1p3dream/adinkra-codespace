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
    // Count the full interval and compare to the number of matching keys, without constructing the branch list.
    fn price(a: &Table, i: usize) -> i64 {
        let w = a.keys[i];
        let d = [w[1], w[2], w[3], w[4], w[0] % 2];
        let cnt = d.windows(2).map(|z| 1 + (z[0] - z[1]) / 2).product::<i64>();
        let mut hit = 0;
        let mut pr = 0;
        for &q in &a.keys {
            if q[0] == w[0] && (1..=4).all(|j| d[j] <= q[j] && q[j] <= d[j - 1]) {
                hit += 1;
                pr += dim(q);
            }
        }
        if cnt == hit {
            pr
        } else {
            i64::MAX / 3
        }
    }
    pub fn run() {
        let a = data();
        let mut x = vec![28, 29, 27, 28, 18, 19, 21, 15];
        println!("cost {}", x.iter().map(|&i| dim(a.keys[i])).sum::<i64>());
        for r in constraints(&a) {
            if x.iter().map(|&i| r[i]).sum::<i64>() < 0 {
                println!(
                    "deficit {:?} fixes {:?}",
                    x.iter().map(|&i| r[i]).collect::<Vec<_>>(),
                    (0..13).filter(|&i| r[i] > 0).collect::<Vec<_>>()
                )
            }
        }
        for (w, r) in &a.rows {
            if x.iter().map(|&i| r[i]).sum::<i64>() < 0 {
                println!("row {w:?}")
            }
        }
    }
}
fn main() {
    audit::run()
}
