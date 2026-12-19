mod fr {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    fn emit(mask: u16, j: usize, k: usize) -> Option<(u16, i128)> {
        let n = mask ^ (1 << j);
        if n & (1 << k) != 0 {
            return None;
        }
        let y =
            sign(((mask & ((1 << j) - 1)).count_ones() + (n & ((1 << k) - 1)).count_ones()) as u32);
        Some((n | (1 << k), y.0))
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        let ch = fs::read(&a[1]).unwrap();
        let mut cnt = Map::new();
        for x in std::str::from_utf8(&ch)
            .unwrap()
            .lines()
            .filter(|x| x.starts_with("1408 Fock1"))
        {
            let gp = (x.split_ascii_whitespace().nth(1).unwrap().as_bytes()[10] - b'0') as u32;
            let s = x[x.find('[').unwrap()..]
                .split_once(']')
                .unwrap()
                .0
                .to_string()
                + "]";
            let w: W = serde_json::from_str(&s).unwrap();
            let v: Vec<usize> = serde_json::from_str(x.split_once(" grades ").unwrap().1).unwrap();
            for d in [6, 8] {
                cnt.insert((d, gp, w), v[d]);
            }
        }
        let ids: Vec<_> = (0..32usize).filter(|s| s.count_ones() % 2 == 1).collect();
        let mut out = vec![];
        for d in [6, 8] {
            for gp in 0..2 {
                for kind in [560, 144] {
                    for chi in 0..2 {
                        let (top, p) = projection(kind, chi);
                        let w = suw(top);
                        let mut eq = Map::<(usize, u16, Src), usize>::new();
                        let mut ncol = 0;
                        let mut charge = 0;
                        let mut maxg = 0;
                        let mut maxterms = 0;
                        for mask in 0..=65535u16 {
                            if mask.count_ones() != d {
                                continue;
                            }
                            let ww: W = std::array::from_fn(|i| {
                                ids.iter()
                                    .enumerate()
                                    .filter(|(b, _)| mask >> b & 1 != 0)
                                    .map(|(_, s)| sw(*s)[i])
                                    .sum()
                            });
                            let mut ng = 0;
                            for aa in 0..10 {
                                for bb in aa + 1..10 {
                                    for s in 0..32usize {
                                        if s.count_ones() % 2 != gp {
                                            continue;
                                        }
                                        let g = [aa, bb, s];
                                        let u = suw(g);
                                        if (0..5).any(|i| ww[i] + u[i] != w[i]) {
                                            continue;
                                        }
                                        ncol += 1;
                                        ng += 1;
                                        let mut terms = 0;
                                        for ((k, l), _) in tr(g) {
                                            *eq.entry((0, mask, [k, 0, l])).or_default() += 1;
                                            terms += 1;
                                        }
                                        for r in 0..5 {
                                            for (k, _) in roots(g, r, true) {
                                                *eq.entry((r + 1, mask, k)).or_default() += 1;
                                                terms += 1;
                                            }
                                            let (e, f) = root(r, true);
                                            for (j, &v) in ids.iter().enumerate() {
                                                if mask >> j & 1 == 0 {
                                                    continue;
                                                }
                                                if let Some((z, _)) = ss(v, e, f) {
                                                    let k = ids.binary_search(&z).unwrap();
                                                    if let Some((m, _)) = emit(mask, j, k) {
                                                        *eq.entry((r + 1, m, g)).or_default() += 1;
                                                        terms += 1;
                                                    }
                                                }
                                            }
                                        }
                                        maxterms = maxterms.max(terms);
                                    }
                                }
                            }
                            if ng > 0 {
                                charge += 1;
                                maxg = maxg.max(ng);
                            }
                        }
                        let pb = pab(p, top);
                        let k = cnt[&(d as usize, gp, w)];
                        out.push(json!({"degree":d,"geometry":gp,"source":kind,"chirality":chi,"columns":ncol,"rows":eq.len(),"nnz":eq.values().sum::<usize>(),"max_row_nnz":eq.values().copied().max().unwrap_or(0),"max_column_nnz":maxterms,"nonempty_charge_groups":charge,"max_geom_in_charge_group":maxg,"expected_highest_nullity":k,"expected_rank":ncol-k,"probe_word_lengths":pb.keys().map(|x|x.len()).collect::<Vec<_>>() }));
                    }
                }
            }
        }
        println!(
            "{}",
            json!({"schema":"p05-hom6-8-source-sparsity-preflight-v1","character_sha":h(&ch),"charge_half":1,"cases":out})
        );
    }
}
fn main() {
    fr::go();
}
