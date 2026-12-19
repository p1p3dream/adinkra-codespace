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
        assert!(a.keys.windows(2).all(|z| z[0] < z[1]));
        assert!(a
            .keys
            .iter()
            .all(|w| w.iter().all(|&j| j % 2 == w[0] % 2) && w.windows(2).all(|x| x[0] >= x[1])));
        let mut pairs = M::new();
        for (j, &y) in a.keys.iter().enumerate().rev() {
            let n = y[0] + 1;
            if n < 5 {
                continue;
            }
            let u = if n % 2 == 1 { dim(y) } else { price(&a, j) };
            for (i, w) in a.keys.iter().enumerate() {
                if w[0] != n
                    || [27, 28, 42, 43].contains(&i)
                    || w[1] == n
                    || w[1] > n - 6 && y[1] <= w[1]
                {
                    continue;
                }
                let sum = price(&a, i) + u;
                if sum < 30690 {
                    pairs.insert((i, j), sum);
                }
            }
        }
        let parse = |s: &str| {
            let mut p = M::new();
            for l in s.lines().filter(|l| l.starts_with('n')) {
                let z = nums(l);
                let i = z[1] as usize;
                for chunk in nums(l.split_once(" sum ").unwrap().1).chunks_exact(2) {
                    assert!(p.insert((i, chunk[0] as usize), chunk[1]).is_none());
                }
            }
            p
        };
        let log = include_str!("ten_price30690.log");
        assert_eq!(parse(log), pairs);
        assert_ne!(parse(&log.replace("(18, 27962)", "(18, 27963)")), pairs);
        println!(
            "interval and square-difference check {} pairs, price mutation rejected",
            pairs.len()
        );
        let adj = |i: usize| {
            a.rows[&[13, 3, 3, 1, 1]][i]
                - (2..=4)
                    .map(|j| {
                        let mut w = [14, 0, 0, 0, 0];
                        w[1..=j].fill(2);
                        a.rows[&w][i]
                    })
                    .sum::<i64>()
        };
        let mut v = vec![];
        for (i, &w) in a.keys.iter().enumerate() {
            if w[0] <= 7 && adj(i) > 0 {
                v.push((dim(w), i, adj(i)));
            }
        }
        v.sort();
        assert!(v[0].0 >= 10560);
        println!("rho positives {v:?}");
        assert_eq!((adj(77), adj(104)), (-1, -1));
        let sum = |ii: &[usize]| ii.iter().map(|&i| dim(a.keys[i])).sum::<i64>();
        let cheap = sum(&[77, 44, 44, 45]);
        let even = cheap + dim(a.keys[104]);
        assert!(cheap + v[0].0 >= 30690);
        assert!(even + dim(a.keys[77]) + dim(a.keys[44]) >= 30690);
        assert_eq!(price(&a, 44) + price(&a, 29), 30690);
        assert_eq!(price(&a, 44) + price(&a, 32), 30658);
        assert_eq!(price(&a, 47) + price(&a, 32), 30966);
        assert_eq!(
            a.keys
                .iter()
                .map(|&k| dim(k))
                .filter(|&d| d <= 32)
                .sum::<i64>(),
            43
        );
        println!("m15 floor {cheap}; m16 floor {even}; positives too costly; next 30690");
        let slot = include_str!("ten_levi_lift.log");
        for line in [
            "[3, 1, 1, 1] [4] rank 160/162 exact [[0, 4, 5], [0, 1, 4, 5]]",
            "[3, 3, 3, 3] [4] rank 11/11 exact []",
            "[3, 1, 1, 1] [1, 4] rank 161/162 exact [[0, 1, 4, 5]]",
            "[3, 1, 1, 1] [0, 2, 3] rank 161/162 exact [[0, 2, 3, 4, 5, 6, 9]]",
            "[3, 3, 3, 3] [0, 2, 3] rank 10/11 exact [[0, 1, 2, 3, 6]]",
        ] {
            assert!(slot.lines().any(|l| l == line));
        }
        let rays = include_str!("six-local/end77/graph-12.log")
            .lines()
            .find(|s| s.starts_with("k=12 weight=[3, 3, 3, 3]"))
            .unwrap();
        let read = |m: &str| {
            let x = nums(rays.split_once(m).unwrap().1);
            [x[0], x[1]]
        };
        let det = |a: [i64; 2], b: [i64; 2]| a[0] * b[1] - a[1] * b[0];
        let x = read("60152, [");
        let y = read("60138, [");
        assert_eq!(det(x, y), 8);
        assert_eq!(det(x, x), 0);
        let gram = nums(include_str!("ten_flip77_z.log").lines().last().unwrap());
        let trace = [1, 7, 21, 35]
            .iter()
            .enumerate()
            .map(|(i, d)| gram[5 * i] * (105 / d))
            .sum::<i64>();
        assert_eq!(trace, 0);
        assert!(gram[3] != 0);
        println!("F slots, equal swap signs count, separation determinant 8 and duplicate rejected; floor {}",30690i64*65536);
    }
}
fn main() {
    audit::run()
}
