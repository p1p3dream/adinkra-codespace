// No slice counts: take only single D5 types that can descend in a B5 lift.
fn main() {
    let mut full = vec![];
    let mut sizes = vec![];
    let mut names = vec![];
    for line in include_str!("../mixed/sieve.log")
        .lines()
        .filter(|s| s.starts_with("weights "))
    {
        let it = line
            .split_once("layers [")
            .unwrap()
            .1
            .split_once(']')
            .unwrap();
        let last = line.split_once(']').unwrap().0.split(", ").last().unwrap();
        let size =
            it.1.split_whitespace()
                .nth(1)
                .unwrap()
                .parse::<usize>()
                .unwrap();
        let cnt = it.0.split(", ").count();
        full.push(if last == "0" { cnt } else { 1 });
        sizes.push(size * if last == "0" { 1 } else { 2 });
        names.push(if last == "0" { Some(size) } else { None });
    }
    let rows = include_str!("one_side.log")
        .lines()
        .filter(|s| s.starts_with("pass "))
        .map(|s| {
            s.split_once('[')
                .unwrap()
                .1
                .trim_end_matches(']')
                .split(", ")
                .map(|i| i.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 657);
    assert_eq!(
        full.iter().zip(&sizes).map(|(a, b)| a * b).sum::<usize>(),
        65536
    );
    let mut left = vec![];
    for (i, &tag) in names.iter().enumerate() {
        if let Some(n) = tag {
            let mut x = full.clone();
            x[i] -= 1;
            let pass = rows.contains(&x);
            println!("single {n}: complementary one-sided lift {pass}");
            if pass {
                left.push(n)
            }
        }
    }
    assert_eq!(left, [1, 770, 660]);
}
