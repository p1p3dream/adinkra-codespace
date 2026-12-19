// Independent highest-line construction: signed changes of chamber followed
// by four simple raises on spin signs. Dimensions by orthogonal branching.
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    io::{self, Read},
};
fn paths(n: usize, w: &[i32], cache: &mut BTreeMap<(usize, Vec<i32>), u64>) -> u64 {
    if n == 2 {
        return 1;
    }
    let key = (n, w.to_vec());
    if let Some(v) = cache.get(&key) {
        return *v;
    }
    let mut rows = vec![vec![]];
    for i in 0..(n - 1) / 2 {
        let lower = if i + 1 == w.len() {
            -w[i]
        } else {
            w[i + 1].abs()
        };
        rows = rows
            .into_iter()
            .flat_map(|p| {
                (lower..=w[i]).step_by(2).map(move |v| {
                    let mut q = p.clone();
                    q.push(v);
                    q
                })
            })
            .collect();
    }
    let d = rows.iter().map(|a| paths(n - 1, a, cache)).sum();
    cache.insert(key, d);
    d
}
fn chamber(m: u16, labels: &[usize; 16]) -> Option<Vec<i32>> {
    // Encode a negative coordinate by bit 1. Flip and sort the four columns.
    let mut columns = [0u16; 4];
    for i in 0..16 {
        if (m >> i) & 1 != 0 {
            for j in 0..4 {
                if labels[i] >> j & 1 != 0 {
                    columns[j] |= 1 << i
                }
            }
        }
    }
    for c in &mut columns {
        if c.count_ones() * 2 > m.count_ones() {
            *c ^= m;
        }
    }
    columns.sort_by_key(|x| x.count_ones());
    let mut set = BTreeSet::new();
    for i in 0..16 {
        if m >> i & 1 != 0 {
            let v = columns
                .iter()
                .enumerate()
                .map(|(j, c)| (((c >> i) & 1) as usize) << j)
                .sum::<usize>();
            assert!(set.insert(v));
        }
    }
    for &v in &set {
        for j in 0..3 {
            if v >> j & 3 == 1 && !set.contains(&(v ^ (3 << j))) {
                return None;
            }
        }
        if v & 8 != 0 && !set.contains(&(v ^ 8)) {
            return None;
        }
    }
    Some(
        columns
            .iter()
            .map(|c| m.count_ones() as i32 - 2 * c.count_ones() as i32)
            .collect(),
    )
}
fn main() {
    two_examples();
    gram();
    let g = fs::read(env::args().nth(1).unwrap()).unwrap();
    let entry = |a: usize, i: usize, j: usize| {
        i16::from_le_bytes(std::array::from_fn(|b| {
            g[72 + 2048 * a + 64 * i + 2 * j + b]
        })) as i64
    };
    let mut codes = [0usize; 16];
    for a in 2..6 {
        let mut scale = None;
        for j in 0..16 {
            let val = (0..32)
                .map(|i| entry(a, j, i) * entry(a + 5, i, j))
                .sum::<i64>();
            let rev = (0..32)
                .map(|i| entry(a + 5, j, i) * entry(a, i, j))
                .sum::<i64>();
            assert!(val == 0 || rev == 0);
            let val = if val == 0 { -rev } else { val };
            if scale.is_none() {
                scale = Some(val);
            }
            let h = scale.unwrap();
            assert!(h != 0);
            if val == -h {
                codes[j] |= 1 << (a - 2);
            } else {
                assert_eq!(val, h)
            }
        }
    }
    assert_eq!(codes.into_iter().collect::<BTreeSet<_>>().len(), 16);
    let mut text = String::new();
    io::stdin().read_to_string(&mut text).unwrap();
    let target = "[0,0,7,[0,1,2,8,9,10,11,12,13,14,15],";
    assert_eq!(text.matches(target).count(), 1);
    let (coeff, _) = text.split_once(target).unwrap().1.split_once(']').unwrap();
    assert_eq!(
        coeff,
        "-15795664071732294499833728356976368272408576,458961804539403569549767"
    );
    let mut cache = BTreeMap::new();
    let mut out = BTreeMap::new();
    for k in 0..32u16 {
        let m = k << 3;
        // wedge in increasing application order and contract in reverse.
        let mut word = 65287u16;
        let mut sign = 1;
        for i in (3..8).chain((3..8).rev()) {
            if m >> i & 1 == 1 {
                if (word & ((1 << i) - 1)).count_ones() % 2 == 1 {
                    sign = -sign
                }
                word ^= 1 << i;
            }
        }
        assert_eq!((word, sign), (65287, 1));
        if let Some(w) = chamber(m, &codes) {
            let n = paths(9, &w, &mut cache);
            out.entry((m.count_ones(), w)).or_insert((m, n));
        }
    }
    for ((k, w), (m, n)) in &out {
        println!("k={k} mask={m:#06x} doubled={w:?} paths={n}");
    }
    let total = out.values().map(|(_, n)| n).sum::<u64>();
    assert_eq!(total, 4512);
    assert!(chamber(0x8001, &codes).is_none());
    assert_eq!(paths(9, &[2, 2, 0, 0], &mut cache), 36);
    assert_eq!(paths(9, &[2, 2, 2, 0], &mut cache), 84);
    let improved = total + 36;
    assert_eq!(improved, 4548);
    println!(
        "wedge controls=32, base={total}, with faithful degree two={improved}, restored={}, cap={}",
        improved * 256,
        (improved - 1) / 256
    );
}

// Diagonalize the eight hyperbolic pairs by sum and difference, dropping
// nonzero unit scales. The Gram of ordered length-two words is diagonal.
fn gram() {
    let mut actions = Vec::new();
    for i in 0..16 {
        for j in i + 1..16 {
            let mut signed = vec![];
            for m in 0..256u32 {
                if m.count_ones() % 2 != 0 {
                    continue;
                }
                let (mut y, mut c) = (m, 1i32);
                for a in [j, i] {
                    let bit = 1u32 << (a / 2);
                    if (y & (bit - 1)).count_ones() % 2 == 1 {
                        c = -c;
                    }
                    if a % 2 == 1 && y & bit != 0 {
                        c = -c;
                    }
                    y ^= bit;
                }
                signed.push((y, c));
            }
            let trace: i32 = (0..256u32)
                .filter(|m| m.count_ones() % 2 == 0)
                .zip(&signed)
                .map(|(m, &(y, c))| if m == y { c } else { 0 })
                .sum();
            assert_eq!(trace, 0);
            actions.push(signed);
        }
    }
    assert_eq!(actions.len(), 120);
    for (i, a) in actions.iter().enumerate() {
        for (j, b) in actions.iter().enumerate() {
            let prod: i32 = a
                .iter()
                .zip(b)
                .map(|(&(x, c), &(y, d))| if x == y { c * d } else { 0 })
                .sum();
            assert_eq!(prod, if i == j { 128 } else { 0 });
        }
    }
    println!("120 traceless two-words; 14400 entries of the Gram checked");
}

fn two_examples() {
    let masks = [0u32, 15, 40, 68, 125, 130, 187, 215, 240];
    let h = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
    let act = |m: u32, flip: i32| {
        let mut n = 0;
        for (i, label, c) in [(0, 0, 1), (4, 8, -1), (1, 1, flip), (7, 6, -1)] {
            if m & (1 << i) != 0 {
                n += c * 2 * h[15 - label]
            }
        }
        n
    };
    for m in 0..256u32 {
        let bit = |j: u32| ((m >> j) & 1) as i32;
        assert_eq!(act(m, 1), 2 * (bit(0) - bit(4) - bit(1) + bit(7)));
    }
    assert!(masks.iter().all(|&m| act(m, 1) == 0));
    assert_eq!(act(5, 1), 2);
    assert_ne!(act(15, -1), 0);
    println!("two-quotient control: 9 masks killed, mask 5 = 2, reversed sign rejected");
}
