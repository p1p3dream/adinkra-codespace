include!("c1_layer.rs");
fn main() {
    let p = prices().1;
    let read = |w: W, k: W| p[&w].get(&k).copied().unwrap_or(0);
    for w in [
        [0; 5],
        [2, 0, 0, 0, 0],
        [2, 2, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [2, 2, 2, 2, 0],
        [2; 5],
        [1; 5],
        [3, 1, 1, 1, 1],
        [3, 3, 1, 1, 1],
        [3; 5],
    ] {
        let a = read(w, [1; 5]) + read(w, [3, 1, 1, 1, 1]);
        let b = read(w, [0; 5]);
        println!("{w:?} {a}a + {b}b");
    }
    let mut t = vec![];
    for l in include_str!("ten_pf640.log").lines().take(2) {
        let ns = nums(l.split(']').next().unwrap());
        let x = (0..6)
            .map(|i| (11 - 2 * i as i64) * if i % 2 == 0 { 1 } else { -1 } * ns[i + 1])
            .sum::<i64>();
        t.push(x);
    }
    assert_eq!(t, [48, 3]);
    println!("signed Pfaffian prices: {}a + ({})b", t[0] / 2, t[1] - t[0]);
}
