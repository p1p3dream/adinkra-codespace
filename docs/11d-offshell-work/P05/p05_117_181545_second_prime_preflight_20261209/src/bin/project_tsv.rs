use std::{
    fs::File,
    io::{BufRead, BufReader},
};
fn rows(path: &str, reduce: bool) -> impl Iterator<Item = (String, i64)> {
    BufReader::new(File::open(path).unwrap())
        .lines()
        .skip(1)
        .filter_map(move |x| {
            let x = x.unwrap();
            let (key, y) = x.rsplit_once('\t').unwrap();
            let n = y.parse::<i64>().unwrap();
            let z = if reduce { n.rem_euclid(65521) } else { n };
            (z != 0).then(|| (key.to_owned(), z))
        })
}
fn main() {
    let x: Vec<_> = std::env::args().collect();
    assert_eq!(x.len(), 3);
    let (mut a, mut b) = (rows(&x[1], false), rows(&x[2], true));
    let mut n = 0;
    loop {
        match (a.next(), b.next()) {
            (None, None) => break,
            (Some(x), Some(y)) => {
                assert_eq!(x, y);
                n += 1;
            }
            _ => panic!("coverage mismatch"),
        }
    }
    println!("{{\"matched_rows\":{n},\"seed_opened\":false}}");
}
