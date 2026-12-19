fn main() {
    let mut hits = vec![];
    let lines = include_str!("one_side.log");
    let mut total = 0;
    for mask in 1usize..511 {
        let mut v = vec![];
        let mut cost = 0;
        for line in include_str!("../mixed/sieve.log")
            .lines()
            .filter(|l| l.starts_with("weights "))
        {
            let layers = line
                .split("layers [")
                .nth(1)
                .unwrap()
                .split(']')
                .next()
                .unwrap()
                .split(", ")
                .map(|a| a.parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            let size = line
                .split("size ")
                .nth(1)
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse::<i64>()
                .unwrap();
            let last = line
                .split(']')
                .next()
                .unwrap()
                .split(", ")
                .last()
                .unwrap()
                .parse::<i64>()
                .unwrap();
            let r = layers
                .iter()
                .filter(|&&j| mask >> (j.min(16 - j)) & 1 != 0)
                .count() as i64;
            cost += size * r;
            v.push(if last != 0 {
                assert!(r % 2 == 0);
                r / 2
            } else {
                r
            });
        }
        assert_eq!(v.len(), 15);
        total += cost;
        let pat = format!("pass {cost} {v:?}");
        if lines.lines().any(|l| l == pat) {
            hits.push((cost, mask));
        }
    }
    assert_eq!(total, 255 * 65536);
    hits.sort();
    println!(
        "one-sided lifts among unions: {}/510, (size,mask) {hits:?}",
        hits.len()
    );
}
