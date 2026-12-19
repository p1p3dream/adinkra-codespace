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
    type B = [i64; 4];
    fn adj(w: B) -> Vec<B> {
        (0..16)
            .map(|m| std::array::from_fn(|i| w[i] + 2 * (m >> i & 1) - 1))
            .filter(|y: &B| y[3] >= 0 && y.windows(2).all(|a| a[0] >= a[1]))
            .collect()
    }
    pub fn run() {
        let a = data();
        let mut all = Set::new();
        for w in a.rows.keys().filter(|w| w[0] == 14 || w[0] == 13) {
            let h = [w[1], w[2], w[3], w[4]];
            if w[0] == 14 {
                all.extend(adj(h));
            } else {
                all.insert(h);
            }
        }
        let r = |m: i64, w: B| {
            a.rows
                .get(&[m, w[0], w[1], w[2], w[3]])
                .copied()
                .unwrap_or([0; N])
        };
        for i in (27..=77).chain([104]) {
            if dim(a.keys[i]) > 65536 {
                continue;
            }
            let mut cols = vec![];
            for &y in &all {
                let mut val = r(13, y)[i] - adj(y).iter().map(|&h| r(14, h)[i]).sum::<i64>();
                if y == [1; 4] || y == [3, 1, 1, 1] {
                    val += r(15, [1; 4])[i] - r(16, [0; 4])[i];
                }
                if val != 0 {
                    cols.push((y, val))
                }
            }
            println!("key {i} dim {} {cols:?}", dim(a.keys[i]));
        }
    }
}
fn main() {
    audit::run()
}
