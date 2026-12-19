// Receipt reconciliation only. No physical or character enumeration.
include!("c1_layer.rs");
fn main() {
    let dim = [1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320, 660];
    let pk = [
        [0; 5],
        [2, 0, 0, 0, 0],
        [1; 5],
        [2, 2, 0, 0, 0],
        [4, 0, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [2, 2, 2, 2, 0],
        [6, 0, 0, 0, 0],
        [2; 5],
        [3, 1, 1, 1, 1],
        [4, 2, 0, 0, 0],
        [8, 0, 0, 0, 0],
    ];
    let cost = prices().1;
    let mut seen = S::new();
    let mut totals = M::new();
    let mut orig = S::new();
    for l in include_str!("ten_next_band.log")
        .lines()
        .filter(|l| l.contains(" m ["))
    {
        let a = nums(l);
        assert!(orig.insert(a[..12].to_vec()));
    }
    for line in include_str!("ten_band.log").lines().skip(2) {
        let row = nums(line);
        let d = row[0];
        if d < 510 {
            continue;
        }
        assert!(d <= 660);
        let x = &row[1..13];
        assert_eq!(x[11], 0);
        assert_eq!(d, (0..12).map(|j| x[j] * dim[j]).sum::<i64>());
        assert!(seen.insert(row[..13].to_vec()));
        if d < 660 {
            assert!(orig.remove(&row[..12]));
        }
        let get = |w: W| {
            (0..11)
                .map(|i| x[i] * cost[&w].get(&pk[i]).copied().unwrap_or(0))
                .sum::<i64>()
        };
        let [a, v, h, t, u, r, s, g, b, c, z] = [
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
            [4, 4, 0, 0, 0],
        ]
        .map(get);
        assert_eq!(&row[13..19], &[a, v, g, s, b, c]);
        assert_eq!(row[20], r);
        let mut axis = vec![];
        for w in cost.keys().filter(|w| w[1] == 0) {
            for _ in 0..get(*w) {
                axis.push(w[0] / 2);
            }
        }
        assert_eq!(axis.len() as i64, 2 * (x[0] + x[2] + x[5]));
        let distinct = axis.windows(2).all(|w| w[0] != w[1]);
        let isolated = axis
            .iter()
            .any(|i| !axis.contains(&(i - 1)) && !axis.contains(&(i + 1)));
        let why = if a > t.min(u).min(b) {
            "pair"
        } else if v > s {
            "vector"
        } else if a == 2 && t == 2 && u == 2 && b == 2 && c < 4 {
            "five"
        } else if a == 1 && (t.min(u) == 1 || v == s || s == 1) && z == 0 {
            "four"
        } else if a == 1 && (t.min(u) == 1 || v == s || s == 1) && b.max(c) < 3 {
            "one"
        } else if distinct && isolated {
            "axis"
        } else {
            match (d, axis.as_slice()) {
                (550, [3, 3, 7, 7]) => "extreme",
                (605, [0, 0, 3, 4, 4, 7]) | (650, [0, 0, 2, 4, 4, 5]) => "axis-cut",
                (615, [0, 0, 0, 1, 4, 4, 4, 6]) if [a, s, b, c] == [3; 4] => "rank-two",
                (595 | 641, _) if [a, s, v, h] == [0, 1, 1, 0] => "gamma-trace",
                (627 | 647, _) if [a, v, s, g] == [1; 4] => "scalar-row",
                (640, _) if s == 0 => "absent",
                (642, _) if [a, h, r, v, s, g, t, u] == [0, 0, 0, 2, 2, 2, 2, 2] => "three-loops",
                (651, _) if [a, v, h, t, u, r, s, g, b, c] == [2, 1, 0, 3, 3, 0, 3, 1, 3, 3] => {
                    "four-loops"
                }
                (653, _) if [a, t, u, r, b, c] == [1, 2, 2, 0, 2, 2] => "five-loops",
                (660, _) if a == s && v == 0 && x[3] == 4 && x[5] == 4 => "trace",
                _ => panic!("unclassified {line} {axis:?}"),
            }
        };
        *totals.entry(why).or_insert(0) += 1;
        println!("{d} {x:?} {why}");
    }
    assert!(orig.is_empty());
    assert_eq!(seen.len(), 81);
    println!(
        "{} distinct receipts, 78 matched plus 3 endpoints: {totals:?}",
        seen.len()
    );
}
