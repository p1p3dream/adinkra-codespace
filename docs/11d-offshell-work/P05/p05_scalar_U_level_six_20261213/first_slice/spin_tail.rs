// D4-sign pair forces both signs, with no additional tails.
fn main() {
    let mut valid = vec![];
    for i in 0..=7 {
        for j in 0..=i {
            for k in 0..=j {
                for l in 0..=k {
                    let y = [2 * i + 1, 2 * j + 1, 2 * k + 1, 2 * l + 1];
                    let count = (1 + i - j) * (1 + j - k) * (1 + k - l) * (2 + 2 * l);
                    if count <= 2 {
                        valid.push(y)
                    }
                }
            }
        }
    }
    assert_eq!(valid, [[1, 1, 1, 1]]);
    println!("odd B4 top on bounded labels with two sign partners only {valid:?}");
}
