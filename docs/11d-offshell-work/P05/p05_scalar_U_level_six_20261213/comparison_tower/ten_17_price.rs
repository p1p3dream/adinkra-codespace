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
        let mut total = 0;
        let t = 134;
        for (i, &w) in a.keys.iter().enumerate() {
            if w[0] > 8 && i != t {
                if w[0] == 9 {
                    println!("other top {i} price {}", price(&a, i));
                }
                continue;
            }
            let [a1, b, c, d] = [1, 2, 3, 4].map(|j| {
                let mut v = [16, 0, 0, 0, 0];
                v[1..=j].fill(2);
                a.rows[&v][i]
            });
            let price = (a1 + b) * 4608 + (b + c + d) * 14784 + (c + d) * 28160;
            if i == t {
                assert_eq!([a1, b, c, d], [1; 4]);
                assert_eq!(dim(w), 15840);
                continue;
            }
            if price != 0 {
                println!("{i} {:?} price {price} dim {}", [a1, b, c, d], dim(w));
            }
            if price > dim(w) {
                println!("excess {}", price - dim(w));
            }
            total += 1;
        }
        println!("columns {total}");
    }
}
fn main() {
    audit::run()
}
