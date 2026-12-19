mod cert {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn dot(x: P, y: P) -> i128 {
        x.iter().zip(y).map(|(&a, b)| a * b).sum()
    }
    fn rays(l: &str) -> Vec<P> {
        let v = nums(l.split_once(']').unwrap().1);
        assert_eq!(v.len() % 7, 0);
        assert!(!v.is_empty());
        v.chunks(7)
            .map(|x| std::array::from_fn(|i| x[i] as i128))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn run() {
        let a = data();
        let mut faces = M::new();
        let mut spin = M::new();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        for s in include_str!("ten_seven_pf.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
        {
            let key = id(s);
            let r = rays(rank[&key]);
            let m = a.keys[key[0]][0] + 8;
            let mut top = vec![];
            let mut f4 = vec![];
            let mut f3 = vec![];
            for (&w, c) in &a.rows {
                let v = key.map(|i| c[i] as i128);
                if v == [0; 7] || !r.iter().any(|&x| dot(x, v) != 0) {
                    continue;
                }
                let pack = w.iter().fold(0i64, |a, &b| a * 100 + b);
                if w[0] == m {
                    top.push(pack % 100000000);
                }
                if w[..4].iter().sum::<i64>() >= 24 {
                    f4.push(pack);
                }
                if w[..3].iter().sum::<i64>() >= 22 {
                    f3.push(pack);
                }
            }
            spin.entry(top).or_insert(Vec::new()).push(key);
            faces.entry((f4, f3)).or_insert(Vec::new()).push(key);
        }
        for (x, v) in spin {
            println!("top {} {x:?} ex {:?}", v.len(), v[0]);
        }
        for ((x, y), v) in faces {
            println!("face {} {x:?} h3 {y:?} ex {:?}", v.len(), v[0]);
        }
    }
}
fn main() {
    cert::run()
}
