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
        for ids in [
            vec![31, 30, 26],
            vec![28, 29, 19, 21, 18],
            vec![28, 29, 19, 20],
            vec![28, 29, 22, 21],
            vec![28, 29, 24, 22],
        ] {
            let total = ids.iter().map(|&i| dim(a.keys[i])).sum::<i64>();
            let mut losses = vec![];
            for (w, r) in &a.rows {
                let d = ids.iter().map(|&i| r[i]).sum::<i64>();
                if d < 0 {
                    let (cost, i) = a
                        .keys
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| r[*i] > 0)
                        .map(|(i, &t)| (dim(t), i))
                        .min()
                        .unwrap_or((10000000, 999));
                    losses.push((cost, *w, i, d));
                }
            }
            losses.sort();
            losses.reverse();
            println!(
                "{ids:?} {total} losses {} {:?}",
                losses.len(),
                &losses[..losses.len().min(5)]
            );
        }
    }
}
fn main() {
    audit::run()
}
