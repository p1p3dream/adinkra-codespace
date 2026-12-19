mod test {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let inequalities = constraints(&a);
        let m = NAMES.map(|w| a.rows[&w]);
        let admissible = |s: &[usize]| {
            if !s.iter().any(|&i| m[8][i] > 0 || m[9][i] > 0) {
                return false;
            }
            if inequalities
                .iter()
                .any(|row| s.iter().any(|&i| row[i] < 0) && s.iter().all(|&i| row[i] <= 0))
            {
                return false;
            }
            for (w, t) in &a.pf {
                if s.iter().all(|&i| a.rows[w][i] == 0) {
                    let pos = s.iter().any(|&i| t[i] > 0);
                    let neg = s.iter().any(|&i| t[i] < 0);
                    if pos != neg {
                        return false;
                    }
                }
            }
            true
        };
        let mut result = Set::new();
        for i in 0..N {
            if admissible(&[i]) {
                result.insert(vec![i]);
            }
            for j in i + 1..N {
                if admissible(&[j, i]) {
                    result.insert(vec![j, i]);
                }
                for k in j + 1..N {
                    if admissible(&[k, j, i]) {
                        result.insert(vec![k, j, i]);
                    }
                }
            }
        }
        let expected = include_str!("ten_sparse.log")
            .lines()
            .filter(|s| s.starts_with(['1', '2', '3']))
            .map(|s| {
                nums(s.split(']').next().unwrap())[1..]
                    .iter()
                    .map(|&n| n as usize)
                    .collect::<Vec<_>>()
            })
            .collect::<Set<_>>();
        assert_eq!(expected, result);
        assert_eq!(result.len(), 37);
        let mut changed = result.clone();
        changed.pop_first();
        assert_ne!(changed, expected);
        println!("direct support check 762521; match 37, omitted support rejected");
        for s in result.iter().filter(|s| s.len() == 2) {
            let (i, j) = (s[0], s[1]);
            let mut bound = (0, 1);
            let mut ceiling = (1, 0);
            for r in &inequalities {
                if r[i] > 0 && r[j] < 0 && -r[j] * bound.1 > bound.0 * r[i] {
                    bound = (-r[j], r[i]);
                }
                if r[i] < 0 && r[j] > 0 && r[j] * ceiling.1 < ceiling.0 * (-r[i]) {
                    ceiling = (r[j], -r[i]);
                }
            }
            println!("{i}:{j} ratio in {bound:?} .. {ceiling:?}");
            if i == 7 {
                assert_eq!(j, 1);
                assert_eq!(bound.0 * 2, bound.1);
                assert_eq!(ceiling.0, ceiling.1);
                assert_eq!(a.cost[i] + a.cost[j], 24);
                for k in [0, 3, 9] {
                    assert_eq!((m[k][i], m[k][j]), (-1, 1));
                }
                continue;
            }
            if bound.0 * ceiling.1 > bound.1 * ceiling.0 {
                continue;
            }
            let mut lower = None;
            let mut upper = None;
            for (w, r) in &a.rows {
                if r[i] > 0 && r[i] == -r[j] {
                    lower = Some(*w);
                }
                if r[j] > 0 && r[j] == -r[i] {
                    upper = Some(*w);
                }
            }
            println!("lower price {:?}, upper price {:?}", lower, upper);
            let bad =
                a.pf.iter()
                    .find(|(w, t)| t[i] + t[j] != 0 && a.rows[*w][i] + a.rows[*w][j] == 0)
                    .unwrap();
            let r = &a.rows[bad.0];
            println!(
                "at equality {:?}: multiplicities {} {}, weighted {} {}",
                bad.0, r[i], r[j], bad.1[i], bad.1[j]
            );
            assert_eq!(bound.0, bound.1);
            assert_eq!(ceiling.0, ceiling.1);
        }
    }
}
fn main() {
    test::run();
}
