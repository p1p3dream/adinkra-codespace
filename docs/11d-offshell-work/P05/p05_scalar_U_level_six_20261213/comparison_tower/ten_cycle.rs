// Check both the oriented five-cycle sign and the simple-root equations
// on triple wedges. Slots are sorted by their five-bit occupation masks.
use std::collections::BTreeMap;
fn odd(n: u32) -> i64 {
    if n % 2 == 1 {
        -1
    } else {
        1
    }
}
fn sign(a: &[u32]) -> i64 {
    odd(a
        .iter()
        .enumerate()
        .map(|(i, x)| a[..i].iter().filter(|y| *y > x).count() as u32)
        .sum())
}
fn main() {
    let triples = (0..32u32)
        .filter(|m| m.count_ones() == 3)
        .collect::<Vec<_>>();
    let mut slots = vec![];
    for bits in 0u32..1024 {
        if bits.count_ones() != 5 {
            continue;
        }
        let t = (0..10)
            .filter(|&i| bits >> i & 1 == 1)
            .map(|i| triples[i])
            .collect::<Vec<_>>();
        if (0..5).all(|i| t.iter().filter(|&&m| m >> i & 1 == 1).count() == 3) {
            slots.push(t);
        }
    }
    assert_eq!(slots.len(), 12);
    for t in &slots {
        let adj = |x: u32, y: u32| x != y && t.contains(&(31 ^ (1 << x) ^ (1 << y)));
        let mut path = vec![0];
        for _ in 1..5 {
            let u = *path.last().unwrap();
            path.push((0..5).find(|&x| !path.contains(&x) && adj(u, x)).unwrap());
        }
        assert!(adj(path[4], 0));
        let mut p = [0u32; 5];
        for i in 0..5 {
            p[path[i] as usize] = path[(5 - i) % 5];
        }
        assert_eq!(sign(&p), 1);
        let mut u = vec![];
        let mut a = 1;
        for &m in t {
            let w = (0..5)
                .filter(|i| m >> i & 1 == 1)
                .map(|i| p[i])
                .collect::<Vec<_>>();
            a *= sign(&w);
            u.push(w.iter().map(|i| 1 << i).sum::<u32>());
        }
        assert_eq!(sign(&u), 1);
        assert_eq!(sign(&u) * a, -1);
        u.sort();
        assert_eq!(&u, t);
    }
    println!(
        "12 balanced triples; each fixed with sign -1. Forgetting inner wedge signs would give +1."
    );
    let mut rows = BTreeMap::new();
    for (j, t) in slots.iter().enumerate() {
        for i in 0..4 {
            for k in 0..5 {
                if t[k] >> i & 3 != 2 {
                    continue;
                }
                let mut u = t.clone();
                u[k] -= 1 << i;
                if t.contains(&u[k]) {
                    continue;
                }
                let a = sign(&u);
                u.sort();
                rows.entry((i, u)).or_insert([0i64; 12])[j] += a;
            }
        }
    }
    let mut r: Vec<_> = rows.into_values().collect();
    for i in 0..12 {
        let j = (i..r.len()).find(|&j| r[j][i] != 0).unwrap();
        r.swap(i, j);
        for j in i + 1..r.len() {
            let b = r[j][i];
            if b != 0 {
                for k in (i..12).rev() {
                    r[j][k] = r[i][i] * r[j][k] - b * r[i][k];
                }
            }
        }
    }
    println!(
        "simple raises: {} rows, integer pivots {:?}",
        r.len(),
        (0..12).map(|j| r[j][j]).collect::<Vec<_>>()
    );
}
