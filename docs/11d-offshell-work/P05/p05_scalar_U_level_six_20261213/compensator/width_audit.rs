use std::collections::BTreeMap;
fn main() {
    let mut layers = vec![];
    for l in include_str!("../mixed/sieve.log")
        .lines()
        .filter(|l| l.starts_with("weights"))
    {
        let numbers = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|x| !x.is_empty())
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        layers.push((numbers[0], numbers[5]));
    }
    assert_eq!(layers.len(), 15);
    let mut count = 0;
    let mut bins = BTreeMap::new();
    let mut least = 65536;
    let mut n = 0;
    for l in include_str!("one_side.log")
        .lines()
        .filter(|l| l.starts_with("pass "))
    {
        let z = l
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|x| x.parse::<usize>().ok())
            .collect::<Vec<_>>();
        assert_eq!(z.len(), 16);
        let h = layers
            .iter()
            .zip(&z[1..])
            .filter(|(_, k)| **k != 0)
            .map(|(&(a, _), _)| 8 + a)
            .max()
            .unwrap();
        let mut used = [false; 17];
        for (&(_, s), &k) in layers.iter().zip(&z[1..]) {
            if k != 0 {
                used[s] = true;
                used[16 - s] = true;
            }
        }
        let mut choose = vec![1usize];
        for i in 1..=16 {
            choose.push(choose[i - 1] * (17 - i) / i);
        }
        let mut dim = [0usize; 17];
        for j in 0..=8 {
            let copies = used[j..=16 - j].iter().filter(|&&x| !x).count();
            for u in j..j + copies {
                dim[u] += choose[j] - if j == 0 { 0 } else { choose[j - 1] };
            }
        }
        assert_eq!(
            dim.iter().sum::<usize>(),
            used.iter()
                .zip(&choose)
                .filter(|(t, _)| !**t)
                .map(|(_, k)| k)
                .sum::<usize>()
        );
        let f = dim.iter().zip(&choose).position(|(a, b)| a != b).unwrap();
        *bins.entry((h - 8, f)).or_insert(0) += 1;
        let shifts = (0..=32).filter(|d| *d >= h + 2 * f && *d + h <= 32).count();
        if shifts > 0 {
            count += 1;
            least = least.min(z[0]);
        }
        n += 1;
    }
    assert!(include_str!("width.log").starts_with(&format!("(highest,depth) {bins:?},")));
    assert_eq!((n, count, least), (657, 141, 34651));
    println!("whole set of 657 histograms matched. Width excludes {}, unresolved {count}, least remaining right {least} = total {}.",n-count,least*65536);
}
