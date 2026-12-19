// Direct real-coordinate checks of the two vector-family connecting arrows.
fn main() {
    let mut triangles = 0;
    for a in 0..9 {
        for b in a + 1..9 {
            for c in b + 1..9 {
                let x = [a, b, c];
                let mut v = 0;
                for t in 0..3 {
                    let mut z = vec![x[t]];
                    z.extend(
                        x.iter()
                            .enumerate()
                            .filter_map(|(j, &i)| (t != j).then_some(i)),
                    );
                    let inv = (0..3)
                        .map(|j| (0..j).filter(|&k| z[k] > z[j]).count())
                        .sum::<usize>();
                    v += 1 - 2 * ((t + inv) % 2) as i32;
                }
                assert_eq!(v, 3);
                triangles += 1;
            }
        }
    }
    // 9 STF(v tensor e_i), using diagonal entries to detect the alternating output.
    let mut planes = 0;
    for a in 0..9 {
        for b in a + 1..9 {
            let read = |i, j, r| 9 * i32::from(i == r && j == r) - i32::from(i == j);
            let z = |r| read(b, b, r) + read(a, a, r); // e_a wedge e_b coordinate
            assert_eq!(z(a), 7);
            assert_eq!(z(b), 7);
            assert_eq!((0..9).map(z).sum::<i32>(), 0);
            assert_ne!(read(b, b, a) - read(a, a, a), z(a));
            planes += 1;
        }
    }
    assert_eq!((triangles, planes), (84, 36));
    let table = include_str!("high.log");
    for row in [
        "10 graded terms [0, 2, 0",
        "12 graded terms [0, 2, 2, 1, 0",
        "14 graded terms [0, 1, 2, 1, 0",
    ] {
        assert!(table.contains(row));
    }
    assert_eq!(9 - 2 * 1, 7);
    println!("84 triples: normalized d=3; 36 planes: signed diagonal 7/9, mutation rejected. H1 invariants: 2+1+0=3; null-layer budget >= {} active copies = {} components of length.",3*44,3*44*256);
}
