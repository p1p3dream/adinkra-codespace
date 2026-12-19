// Quantifiers: choose a single prime power before any simultaneous diagonalization.
fn main() {
    let mut left = vec![];
    let mut passed = 0;
    for l in include_str!("ten_m5circle.log")
        .lines()
        .filter(|l| l.contains(" index {"))
    {
        let n = l
            .split_whitespace()
            .nth(2)
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let idx: Vec<_> = l
            .split('{')
            .nth(1)
            .unwrap()
            .trim_end_matches('}')
            .split(", ")
            .map(|x| x.parse::<usize>().unwrap())
            .collect();
        let tests = l.split("] [").nth(1).unwrap().split(']').next().unwrap();
        let mut found = false;
        for t in tests.split('(').skip(1) {
            let (p, r) = t.split(')').next().unwrap().split_once(", ").unwrap();
            let p = p.parse::<usize>().unwrap();
            let r = r.parse::<usize>().unwrap();
            assert!(r == p || (p == 3 && r == 9));
            assert!(!idx.is_empty());
            if idx.iter().all(|d| d % p != 0) {
                println!("line {n}: N={r}");
                passed += 1;
                found = true;
                break;
            }
        }
        if !found {
            left.push(n);
        }
    }
    assert_eq!(passed, 102);
    assert_eq!(left, [156, 170, 171]);
    println!("{passed} uniform primes, mod-three exceptions {left:?}");
}
