use std::{collections::BTreeSet, env, fs};
type Key = [i32; 7];
fn read(p: &str) -> BTreeSet<Key> {
    let d = fs::read_to_string(p).unwrap();
    let mut z = BTreeSet::new();
    for l in d.lines().skip(1) {
        let a: Vec<_> = l
            .split('\t')
            .skip(1)
            .map(|x| x.parse::<i32>().unwrap())
            .collect();
        let k: Key = a[..7].try_into().unwrap();
        assert_ne!(a[7], 0);
        assert_eq!(k[0], -k[1]);
        assert!(z.insert(k));
    }
    z
}
fn masks(z: &BTreeSet<Key>, e: i32) -> BTreeSet<i32> {
    z.iter().filter(|k| k[0] == e).map(|k| k[3]).collect()
}
fn main() {
    let a: Vec<_> = env::args().skip(1).map(|p| read(&p)).collect();
    for (i, b) in a.iter().enumerate() {
        for e in [-1, 1] {
            let x = masks(&a[0], e);
            let y = masks(b, e);
            println!(
                "test {i} epsilon {e}: primary {} comparison {} missing {} gained {}",
                x.len(),
                y.len(),
                x.difference(&y).count(),
                y.difference(&x).count()
            );
        }
        println!(
            "test {i} coefficient keys: primary {} comparison {} missing {} gained {}",
            a[0].len(),
            b.len(),
            a[0].difference(b).count(),
            b.difference(&a[0]).count()
        );
    }
    for (i, b) in a.iter().enumerate() {
        let x = masks(b, -1);
        let y = masks(b, 1);
        println!(
            "test {i} source branches: minus-only {}, plus-only {}, common {}",
            x.difference(&y).count(),
            y.difference(&x).count(),
            x.intersection(&y).count()
        );
    }
}
