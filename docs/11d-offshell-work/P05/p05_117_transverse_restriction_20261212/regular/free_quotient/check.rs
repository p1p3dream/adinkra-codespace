use std::fs::read_to_string;
fn nums(s: &str) -> Vec<u64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    let a =
        read_to_string("../../../p05_117_vertex_exact_thresholds_20261209/layers.json").unwrap();
    let b = read_to_string("../../../p05_117_origin_derived_20261209/tor-spectrum.json").unwrap();
    let first = nums(
        a.split_once("\"first_present\":")
            .unwrap()
            .1
            .split_once(']')
            .unwrap()
            .0,
    );
    assert_eq!(first, [3, 4, 4]);
    let mut soc = vec![0u64; 3];
    let mut layers = vec![];
    for s in a.split("\"power\":").skip(1) {
        let n = nums(s.split_once(']').unwrap().0);
        assert_eq!(n.len(), 5);
        assert_eq!(n[0], layers.len() as u64);
        assert_eq!(n[1], n[2..].iter().sum::<u64>());
        for i in 0..3 {
            assert_eq!(n[i + 2] != 0, n[0] < first[i]);
            if n[0] + 1 == first[i] {
                soc[i] = n[i + 2];
            }
        }
        layers.push(n[1]);
    }
    let tor: Vec<u64> = b
        .split("\"i\":10,\"dimension\":")
        .skip(1)
        .map(|s| s.split_once(',').unwrap().0.trim().parse().unwrap())
        .collect();
    assert_eq!(soc, tor);
    assert_eq!(tor.iter().sum::<u64>(), 244838);
    assert_eq!(layers.iter().sum::<u64>(), 329273);
    assert_eq!(layers.len(), 4);
    assert_eq!(layers[0], 2882);
    println!("socle = Tor10 {:?}; total 244838; depth 11 - 9 = 2", soc);
    println!("required cokernel if free fields and onto field map: {:?}; generators 2882; length 329273; Loewy length 4",layers);
}
