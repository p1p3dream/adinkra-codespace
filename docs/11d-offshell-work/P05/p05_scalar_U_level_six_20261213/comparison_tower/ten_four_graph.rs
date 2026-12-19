fn main() {
    let w = [
        [6, 6, 6, 6, 0],
        [7, 7, 5, 5, 1],
        [8, 6, 6, 4, 2],
        [8, 8, 4, 4, 0],
        [9, 5, 5, 5, 3],
        [9, 7, 5, 3, 1],
        [10, 6, 4, 4, 2],
        [10, 6, 6, 2, 0],
        [11, 5, 5, 3, 1],
        [12, 4, 4, 4, 0],
    ];
    let d = [1, 6, 15, 20, 10, 64, 45, 84, 70, 35];
    let mut tab = std::collections::BTreeMap::new();
    for (i, [a, b, c, e, l]) in w.iter().copied().enumerate() {
        let x = (a + b - c - e) / 4;
        let y = (a + c - b - e) / 4;
        let z: i32 = (a + e - b - c) / 4;
        let mut ns = vec![];
        for (j, v) in w.iter().enumerate() {
            if (0..5).all(|k| i32::abs(w[i][k] - v[k]) == 1) {
                ns.push(d[j])
            }
        }
        println!("{} => {ns:?} via {x}{y}{z}", d[i]);
        for h in (y..=x) {
            for t in (z.abs()..=y) {
                tab.entry((h, t)).or_insert_with(Vec::new).push((d[i], l));
            }
        }
    }
    for (k, v) in tab {
        println!("{k:?} : {v:?}");
    }
}
