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
            vec![28, 29, 44, 44, 45, 77],
            vec![28, 29, 44, 44, 45, 77, 104],
            vec![28, 29, 43, 44, 45, 46],
            vec![28, 29, 27, 28, 18, 19, 21],
            vec![28, 29, 18, 19, 21, 22],
        ] {
            let mut miss = vec![];
            let mut ck = |w: W, c: Row, t: Row| {
                let f = ids.iter().map(|&i| c[i]).sum::<i64>();
                let g = ids.iter().map(|&i| t[i]).sum::<i64>();
                if f > 0 || f == 0 && g == 0 {
                    return;
                }
                let mut v = (0..77)
                    .filter(|&i| c[i] > 0 || f == 0 && g.signum() * t[i] < 0)
                    .map(|i| (dim(a.keys[i]), i))
                    .collect::<Vec<_>>();
                v.sort();
                v.truncate(4);
                miss.push((v.first().unwrap().0, w, f, g, v));
            };
            for (w, c) in &a.rows {
                ck(*w, *c, [0; N])
            }
            for (w, t) in &a.pf {
                ck(*w, a.rows.get(w).copied().unwrap_or([0; N]), *t)
            }
            miss.sort();
            println!("{ids:?} {} rows", miss.len());
            for m in miss.iter().rev().take(4) {
                println!("{m:?}")
            }
        }
    }
}
fn main() {
    audit::run()
}
