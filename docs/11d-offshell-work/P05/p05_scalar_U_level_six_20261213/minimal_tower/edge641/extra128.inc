// If there is no 128 in the length-two image then V x 9 factors through gamma.
// Compare gamma_i^2 with gamma_0^2 on each copy, then wedge a third letter.
fn more(gs: &[G], d: u32) -> Vec<Form> {
    let mut extra = vec![];
    for b in 0..2u32 {
        for i in 1..9 {
            for j in 0..16 {
                for mask in (0..65536u32).filter(|s| s.count_ones() == d - 2) {
                    let mut row = Form::new();
                    for (g, sgn) in [(gs[i], 1), (gs[0], -1)] {
                        let x = im(g, j);
                        for l in 0..16 {
                            let y = im(g, l);
                            if x != y && mask & ((1 << x) | (1 << y)) == 0 {
                                let m = mask | (1 << x) | (1 << y);
                                *row.entry((m * 16 + l as u32) * 2 + b).or_default() += sgn
                                    * sg(g, j)
                                    * sg(g, l)
                                    * sign(mask, x)
                                    * sign(mask | (1 << x), y);
                            }
                        }
                    }
                    extra.push(row);
                }
            }
        }
    }
    extra
}
