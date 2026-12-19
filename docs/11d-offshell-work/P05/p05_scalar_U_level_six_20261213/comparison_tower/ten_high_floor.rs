mod four {
    include!("ten_sparse.rs");
    fn pf(w: W) -> i128 {
        (0..5).map(|i| (w[i] + 8 - 2 * i as i64) as i128).product()
    }
    fn below(w: W, u: W) -> bool {
        w[0] % 2 == u[0] % 2 && (0..5).all(|i| w[i] >= u[i] && (i == 4 || u[i] >= w[i + 1]))
    }
    fn scale(w: W) -> i128 {
        if w[0] % 2 == 1 {
            1581170716125
        } else {
            16605388800
        }
    }
    fn dim(x: W) -> i64 {
        let r = [8i128, 6, 4, 2, 0];
        let y: [i128; 5] = std::array::from_fn(|j| r[j] + x[j] as i128);
        let f = |a: [i128; 5]| {
            let mut d = 1;
            for j in 0..5 {
                for i in 0..j {
                    d *= a[i] * a[i] - a[j] * a[j]
                }
            }
            d
        };
        let den = f(r);
        let num = f(y);
        assert_eq!(num % den, 0);
        (num / den) as i64 * if x[4] == 0 { 1 } else { 2 }
    }

    const LO: i64 = 3073;
    const HI: i64 = 5500;
    struct Search {
        a: Table,
        price: Row,
        best: i64,
        visited: usize,
        rules: Vec<Vec<(Row, i64)>>,
        total: u64,
        hits: usize,
    }
    impl Search {
        fn walk(&mut self, x: &mut Row, ids: &[usize], d: i64, supp: usize) {
            self.visited += 1;
            assert!(self.visited < 20000000);
            if d > self.best || supp + ids.len() < 8 {
                return;
            }
            let n = ids.len();
            if let Some((&i, tail)) = ids.split_first() {
                let stop = self.a.cap[i].min((self.best - d) / self.price[i]);
                for t in 0..=stop {
                    let nd = d + t * self.price[i];
                    if nd > self.best {
                        break;
                    }
                    x[i] = t;
                    if self.rules[n].iter().any(|(a, b)| {
                        a[i..].iter().zip(&x[i..]).map(|(u, v)| u * v).sum::<i64>() + b < 0
                    }) {
                        continue;
                    }
                    self.walk(x, tail, nd, supp + usize::from(t > 0));
                }
                x[i] = 0;
                return;
            }
            if d < LO {
                return;
            }
            self.total += 1;
            let pos = (0..N).filter(|&i| x[i] > 0).collect::<Vec<_>>();
            let h = self.a.keys[*pos.last().unwrap()][0];
            if !pos.iter().any(|&i| self.a.keys[i][0] == h - 1) {
                return;
            }
            if (h == 3 || h == 5)
                && pos
                    .iter()
                    .filter(|&&i| self.a.keys[i][0] == h)
                    .all(|&i| self.a.keys[i][1] == 1)
            {
                return;
            }
            if h == 4
                && pos
                    .iter()
                    .filter(|&&i| self.a.keys[i][0] == 4)
                    .all(|&i| i <= 15)
            {
                return;
            }
            if h == 6 && pos.iter().all(|&i| self.a.keys[i][0] != 6 || i <= 43) {
                return;
            }
            let eval = |r: &Row| {
                pos.iter()
                    .map(|&i| r[i] as i128 * x[i] as i128)
                    .sum::<i128>()
            };
            if self
                .a
                .pf
                .iter()
                .any(|(k, row)| eval(&self.a.rows[k]) == 0 && eval(row) != 0)
            {
                return;
            }
            let m = NAMES.map(|k| eval(&self.a.rows[&k]));
            if m[8] + m[9] == 0 {
                return;
            }
            self.hits += 1;
            self.best = d;
            println!(
                "candidate {d} {:?} {m:?}",
                pos.iter().map(|&i| (i, x[i])).collect::<Vec<_>>()
            );
        }
    }
    pub fn go() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let i = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }

        let price = a
            .keys
            .iter()
            .copied()
            .map(dim)
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let mut q = Search {
            a,
            price,
            best: HI,
            visited: 0,
            rules: vec![vec![]; N + 1],
            total: 0,
            hits: 0,
        };
        let ids = (0..N)
            .rev()
            .filter(|&i| q.price[i] <= HI)
            .collect::<Vec<_>>();
        println!(
            "descending {:?}",
            ids.iter().map(|&i| (i, q.price[i])).collect::<Vec<_>>()
        );
        for rule in constraints(&q.a) {
            if !ids.iter().any(|&i| rule[i] < 0) {
                continue;
            }
            let mut bound = 0;
            for (j, &i) in ids.iter().rev().enumerate() {
                if rule[i] != 0 {
                    q.rules[j + 1].push((rule, bound));
                }
                bound += rule[i].max(0) * q.a.cap[i];
            }
        }
        q.walk(&mut [0; N], &ids, 0, 0);
        println!(
            "nodes {} leaves {} hits {} upper {}",
            q.visited, q.total, q.hits, q.best
        );
    }
}
fn main() {
    four::go()
}
