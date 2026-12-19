// Ordered recoupling control. Partitions have 4 rows, last entry is twice Spin(3) spin.
type T = [i64; 5];
const SOURCE: T = [2, 2, 0, 0, 2]; // 20
fn dim(v: T) -> i64 {
    let mut x = v[4] + 1;
    let mut y = 1;
    for i in 0..4 {
        for j in 0..i {
            x *= v[j] - v[i] + (i - j) as i64;
            y *= (i - j) as i64;
        }
    }
    assert_eq!(x % y, 0);
    x / y
}
fn next(v: T) -> Vec<T> {
    let mut out = vec![];
    for i in 0..4 {
        for j in 0..i {
            let mut w = v;
            w[i] += 1;
            w[j] += 1;
            if w[0..4].windows(2).any(|s| s[0] < s[1]) {
                continue;
            }
            let d = w[3];
            for x in &mut w[..4] {
                *x -= d;
            }
            for s in [v[4] - 1, v[4] + 1] {
                if s >= 0 {
                    w[4] = s;
                    assert!(!out.contains(&w));
                    out.push(w);
                }
            }
        }
    }
    assert_eq!(out.iter().copied().map(dim).sum::<i64>(), 12 * dim(v));
    out
}
fn cas(t: T) -> i64 {
    let n = t[..4].iter().sum::<i64>();
    4 * (0..4)
        .map(|i| t[i] * (t[i] + 3 - 2 * i as i64))
        .sum::<i64>()
        - n * n
}
fn main() {
    let target = [2, 2, 2, 0, 1];
    let hook = [3, 2, 1, 0, 1];
    let bar = [3, 3, 2, 0, 0];
    let adj = [2, 1, 1, 0, 0];
    assert_eq!(
        [SOURCE, hook, bar, adj, target].map(dim),
        [60, 128, 45, 15, 20]
    );
    let mut paths = 0;
    let mut passed = 0;
    let mut spin_only = 0;
    for u in next(SOURCE) {
        for v in next(u) {
            if !next(v).contains(&target) {
                continue;
            }
            paths += 1;
            let a = cas(u);
            let b = cas(v);
            let keep = (a - cas([1, 1, 0, 0, 1])) * (b - cas(adj)) * (8 - v[4] * (v[4] + 2));
            let spin = u[4] == 1 && v[4] == 0;
            if spin {
                spin_only += 1;
            }
            println!("{u:?} {v:?} scaled Casimirs {a} {b} selector {keep} spin {spin}");
            assert_eq!(keep != 0, (u, v) == (hook, bar));
            passed += i32::from(keep != 0);
        }
    }
    assert_eq!((paths, passed), (9, 1));
    assert!(spin_only >= 2);
    for u in [[2, 0, 0, 0, 3], [1, 1, 0, 0, 3]] {
        let paths = next(u)
            .into_iter()
            .filter(|&v| next(v).contains(&target))
            .collect::<Vec<_>>();
        assert_eq!(paths, vec![[2, 1, 1, 0, 2]]);
    }
    println!("Pieri full ordered tree: {paths} channels; Spin(3) alone keeps {spin_only}; combined selector keeps {passed}");
    // Columns +++, ++-, +-+, +--, -++, -+-, --+, --- on a highest triplet.
    // Only --- remains. Its image has weight -1, with raising coefficient exactly one.
    for w in 0..8u32 {
        let minus = w.count_ones() as i64;
        let out = 2 + 3 - 2 * minus;
        if w == 7 {
            assert_eq!(out, -1);
            assert_eq!((1 - out) / 2, 1);
            for i in 0..3 {
                assert!((w ^ (1 << i)) < 7);
            }
        }
    }
    println!("raising detects ---; three raised inputs have a plus");
}
