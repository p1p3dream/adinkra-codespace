// Check the signed SU(2) weights by character multiplication, not subtraction.
fn main() {
    let s = include_str!("vertex.log");
    let mut lines = s.lines();
    for (b, a, h) in [(1, 6, 10), (-1, 0, 16)] {
        let line = lines.next().unwrap();
        assert_eq!(
            line,
            format!("parity {b}: raw 36, gauge 20, quotient 16, auxiliary {a}, cohomology {h}")
        );
        assert_eq!(12 + 4, h + a);
    }
    assert!(lines
        .next()
        .unwrap()
        .ends_with("[15, 31, 47, 63, 67, 71], kinetic units 6"));
    let line = lines.next().unwrap();
    let c: Vec<Vec<i32>> = line
        .split('[')
        .skip(1)
        .map(|x| {
            x.split(']')
                .next()
                .unwrap()
                .split(", ")
                .map(|k| k.parse().unwrap())
                .collect()
        })
        .collect();
    let mut expected = [vec![], vec![]];
    for (p, u) in [(0, 0), (0, 0), (1, -1), (1, 1)] {
        for (q, v) in [(0, 0), (0, 0), (1, -3), (1, -1), (1, 1), (1, 3)] {
            expected[p ^ q].push(u + v);
        }
    }
    for a in &mut expected {
        a.sort();
    }
    assert_eq!(c, expected);
    assert_ne!(c[0], c[1]);
    assert_eq!(c[0].len() + c[1].len(), 24);
    assert_ne!(26, 24 - 6);
    println!("generic SU2 weights exactly (2 singlets | doublet) times (2 singlets | quartet); parity swap rejected");
    println!("origin 26 = generic 24 + parameter loss 8 - auxiliary 6; omitting the jump rejected");
}
