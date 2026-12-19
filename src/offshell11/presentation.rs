//! Certificate checks only. Syzygy generation and completeness are not implemented.
use crate::offshell11::polynomial::Monomial;
use crate::offshell11::scalar::ExactScalar;
use crate::offshell11::sparse_map::{MapError, TypedMap};
use std::collections::BTreeMap;

/// Exact small constant-matrix rank certificate: factorization supplies the
/// upper bound; a nonzero square minor supplies the lower bound.
pub fn verify_constant_rank_certificate(
    target: &TypedMap,
    left: &TypedMap,
    right: &TypedMap,
    rows: &[u64],
    columns: &[u64],
) -> Result<bool, MapError> {
    let rank = left.domain.dimension;
    if rank > 6 || rows.len() as u64 != rank || columns.len() as u64 != rank {
        return Err(MapError::ResourceLimit);
    }
    if target.ideal != crate::offshell11::sparse_map::Ideal::None
        || left.ideal != target.ideal
        || right.ideal != target.ideal
    {
        return Err(MapError::RingMismatch);
    }
    if rows.iter().any(|r| *r >= target.codomain.dimension)
        || columns.iter().any(|c| *c >= target.domain.dimension)
        || rows.iter().collect::<std::collections::BTreeSet<_>>().len() != rows.len()
        || columns
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            != columns.len()
    {
        return Err(MapError::InvalidEncoding);
    }
    if target
        .terms()
        .chain(left.terms())
        .chain(right.terms())
        .any(|(key, _)| key.monomial.total_degree() != 0)
    {
        return Err(MapError::InvalidEncoding);
    }
    if left.compose(right)? != *target {
        return Ok(false);
    }
    let mut matrix = vec![vec![ExactScalar::zero(target.field); rank as usize]; rank as usize];
    for (key, c) in target.terms() {
        if let (Some(i), Some(j)) = (
            rows.iter().position(|r| *r == key.row),
            columns.iter().position(|col| *col == key.col),
        ) {
            matrix[i][j] = c.clone();
        }
    }
    Ok(!determinant(&matrix, target.field)?.is_zero())
}
#[derive(Clone, Debug)]
pub struct ConstantRankCertificate {
    pub left: TypedMap,
    pub right: TypedMap,
    pub rows: Vec<u64>,
    pub columns: Vec<u64>,
}
impl ConstantRankCertificate {
    pub fn verified_rank(&self, target: &TypedMap) -> Result<Option<u64>, MapError> {
        if verify_constant_rank_certificate(
            target,
            &self.left,
            &self.right,
            &self.rows,
            &self.columns,
        )? {
            Ok(Some(self.left.domain.dimension))
        } else {
            Ok(None)
        }
    }
}
/// Complete exactness at one finite constant-matrix middle space only.
pub fn verify_constant_middle_exactness(
    relations: &TypedMap,
    syzygies: &TypedMap,
    relation_rank: &ConstantRankCertificate,
    syzygy_rank: &ConstantRankCertificate,
) -> Result<bool, MapError> {
    if !relations.compose(syzygies)?.is_zero() {
        return Ok(false);
    }
    let Some(r) = relation_rank.verified_rank(relations)? else {
        return Ok(false);
    };
    let Some(z) = syzygy_rank.verified_rank(syzygies)? else {
        return Ok(false);
    };
    Ok(r.checked_add(z) == Some(relations.domain.dimension))
}
fn determinant(
    matrix: &[Vec<ExactScalar>],
    field: crate::offshell11::scalar::Field,
) -> Result<ExactScalar, MapError> {
    if matrix.is_empty() {
        return Ok(ExactScalar::one(field));
    }
    let mut sum = ExactScalar::zero(field);
    for col in 0..matrix.len() {
        let minor: Vec<_> = matrix[1..]
            .iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter_map(|(j, x)| if j == col { None } else { Some(x.clone()) })
                    .collect()
            })
            .collect();
        let mut term = matrix[0][col].multiply(&determinant(&minor, field)?)?;
        if col % 2 == 1 {
            term = term.negate();
        }
        sum = sum.add(&term)?;
    }
    Ok(sum)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Presentation {
    pub relations: TypedMap,
}
impl Presentation {
    /// Complete homogeneous degree-sector separation in the free polynomial module.
    /// Each relation column must be homogeneous. This does not handle quotient rings.
    pub fn verify_degree_separator(
        &self,
        target: &TypedMap,
        degree: u32,
        weights: &[(u64, Monomial, ExactScalar)],
    ) -> Result<bool, MapError> {
        if self.relations.codomain != target.codomain || target.domain.dimension != 1 {
            return Err(MapError::BasisMismatch);
        }
        if self.relations.field != target.field || self.relations.ideal != target.ideal {
            return Err(MapError::RingMismatch);
        }
        if self.relations.ideal != crate::offshell11::sparse_map::Ideal::None {
            return Err(MapError::RingMismatch);
        }
        let mut functional = BTreeMap::new();
        for (row, monomial, coefficient) in weights {
            if *row >= target.codomain.dimension || monomial.total_degree() != degree {
                return Err(MapError::InvalidEncoding);
            }
            coefficient.validate()?;
            if coefficient.field() != target.field {
                return Err(MapError::RingMismatch);
            }
            if functional
                .insert((*row, *monomial), coefficient.clone())
                .is_some()
            {
                return Err(MapError::InvalidEncoding);
            }
        }
        if target
            .terms()
            .any(|(key, _)| key.monomial.total_degree() != degree)
        {
            return Err(MapError::InvalidEncoding);
        }
        let evaluate = |terms: &[(u64, Monomial, ExactScalar)]| -> Result<ExactScalar, MapError> {
            let mut sum = ExactScalar::zero(target.field);
            for (row, monomial, coefficient) in terms {
                if let Some(weight) = functional.get(&(*row, *monomial)) {
                    sum = sum.add(&weight.multiply(coefficient)?)?;
                }
            }
            Ok(sum)
        };
        let target_terms: Vec<_> = target
            .terms()
            .map(|(key, coefficient)| (key.row, key.monomial, coefficient.clone()))
            .collect();
        if evaluate(&target_terms)?.is_zero() {
            return Ok(false);
        }

        let mut columns: BTreeMap<u64, Vec<(u64, Monomial, ExactScalar)>> = BTreeMap::new();
        for (key, coefficient) in self.relations.terms() {
            columns
                .entry(key.col)
                .or_default()
                .push((key.row, key.monomial, coefficient.clone()));
        }
        for column in columns.values() {
            let generator_degree = column[0].1.total_degree();
            if column
                .iter()
                .any(|(_, m, _)| m.total_degree() != generator_degree)
            {
                return Err(MapError::InvalidEncoding);
            }
            if generator_degree > degree {
                continue;
            }
            let mut multipliers = Vec::new();
            enumerate_degree_monomials(
                degree - generator_degree,
                0,
                &mut [0; 11],
                &mut multipliers,
                10_000,
            )?;
            for multiplier in multipliers {
                let shifted: Vec<_> = column
                    .iter()
                    .map(|(r, m, c)| Ok((*r, m.checked_multiply(&multiplier)?, c.clone())))
                    .collect::<Result<_, MapError>>()?;
                if !evaluate(&shifted)?.is_zero() {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
    pub fn verify_syzygy(&self, candidate: &TypedMap) -> Result<bool, MapError> {
        Ok(self.relations.compose(candidate)?.is_zero())
    }
    pub fn verify_membership(
        &self,
        target: &TypedMap,
        witness: &TypedMap,
    ) -> Result<bool, MapError> {
        let image = self.relations.compose(witness)?;
        if image.domain != target.domain || image.codomain != target.codomain {
            return Err(MapError::BasisMismatch);
        }
        if image.field != target.field || image.ideal != target.ideal {
            return Err(MapError::RingMismatch);
        }
        Ok(image == *target)
    }
}
fn enumerate_degree_monomials(
    remaining: u32,
    axis: usize,
    current: &mut [u16; 11],
    output: &mut Vec<Monomial>,
    cap: usize,
) -> Result<(), MapError> {
    if axis == 10 {
        current[10] = u16::try_from(remaining).map_err(|_| {
            MapError::Polynomial(crate::offshell11::polynomial::PolynomialError::ExponentOverflow)
        })?;
        if output.len() >= cap {
            return Err(MapError::ResourceLimit);
        }
        output.push(Monomial(*current));
        return Ok(());
    }
    for exponent in 0..=remaining {
        current[axis] = u16::try_from(exponent).map_err(|_| {
            MapError::Polynomial(crate::offshell11::polynomial::PolynomialError::ExponentOverflow)
        })?;
        enumerate_degree_monomials(remaining - exponent, axis + 1, current, output, cap)?;
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::offshell11::polynomial::Monomial;
    use crate::offshell11::scalar::{ExactScalar, Field};
    use crate::offshell11::sparse_map::{Basis, MapTerm, TermKey};
    use num_bigint::BigInt;
    fn b(c: char, n: u64) -> Basis {
        Basis::new(c.to_string().repeat(64), n).unwrap()
    }
    fn t(row: u64, col: u64, n: i64) -> MapTerm {
        MapTerm {
            key: TermKey {
                row,
                col,
                monomial: Monomial::constant(),
            },
            coefficient: ExactScalar::rational(BigInt::from(n), 1.into()).unwrap(),
        }
    }
    fn tp(row: u64, col: u64, x: u16, y: u16, n: i64) -> MapTerm {
        let mut exponents = [0u16; 11];
        exponents[0] = x;
        exponents[1] = y;
        MapTerm {
            key: TermKey {
                row,
                col,
                monomial: Monomial(exponents),
            },
            coefficient: ExactScalar::rational(BigInt::from(n), 1.into()).unwrap(),
        }
    }
    #[test]
    fn explicit_membership_and_syzygy_witnesses() {
        let f0 = b('a', 1);
        let f1 = b('b', 2);
        let f2 = b('c', 1);
        let input = b('d', 1);
        let r = TypedMap::from_terms(
            f1.clone(),
            f0.clone(),
            Field::Rational,
            0,
            [t(0, 0, 2), t(0, 1, 4)],
        )
        .unwrap();
        let z = TypedMap::from_terms(
            f2,
            f1.clone(),
            Field::Rational,
            0,
            [t(0, 0, -2), t(1, 0, 1)],
        )
        .unwrap();
        let p = Presentation { relations: r };
        assert!(p.verify_syzygy(&z).unwrap());
        let w = TypedMap::from_terms(input.clone(), f1, Field::Rational, 0, [t(0, 0, 3)]).unwrap();
        let x = TypedMap::from_terms(input, f0, Field::Rational, 0, [t(0, 0, 6)]).unwrap();
        assert!(p.verify_membership(&x, &w).unwrap());
        let middle_r = b('e', 1);
        let left_r = TypedMap::from_terms(
            middle_r.clone(),
            p.relations.codomain.clone(),
            Field::Rational,
            0,
            [t(0, 0, 1)],
        )
        .unwrap();
        let right_r = TypedMap::from_terms(
            p.relations.domain.clone(),
            middle_r,
            Field::Rational,
            0,
            [t(0, 0, 2), t(0, 1, 4)],
        )
        .unwrap();
        let middle_z = b('f', 1);
        let left_z = TypedMap::from_terms(
            middle_z.clone(),
            z.codomain.clone(),
            Field::Rational,
            0,
            [t(0, 0, -2), t(1, 0, 1)],
        )
        .unwrap();
        let right_z =
            TypedMap::from_terms(z.domain.clone(), middle_z, Field::Rational, 0, [t(0, 0, 1)])
                .unwrap();
        let rcert = ConstantRankCertificate {
            left: left_r,
            right: right_r,
            rows: vec![0],
            columns: vec![0],
        };
        let zcert = ConstantRankCertificate {
            left: left_z,
            right: right_z,
            rows: vec![1],
            columns: vec![0],
        };
        assert!(verify_constant_middle_exactness(&p.relations, &z, &rcert, &zcert).unwrap());
        let bad = TypedMap::from_terms(
            z.domain.clone(),
            z.codomain.clone(),
            Field::Rational,
            0,
            [t(0, 0, 1)],
        )
        .unwrap();
        assert!(!verify_constant_middle_exactness(&p.relations, &bad, &rcert, &zcert).unwrap());
    }
    #[test]
    fn independent_toy_polynomial_lift_certificate() {
        // Singular 4.4.1 reports lift([x^2-y^2,xy],x^3)=[x,y].
        // This verifier checks the identity without invoking Singular.
        let f0 = b('e', 1);
        let f1 = b('f', 2);
        let input = b('c', 1);
        let relations = TypedMap::from_terms(
            f1.clone(),
            f0.clone(),
            Field::Rational,
            0,
            [tp(0, 0, 2, 0, 1), tp(0, 0, 0, 2, -1), tp(0, 1, 1, 1, 1)],
        )
        .unwrap();
        let witness = TypedMap::from_terms(
            input.clone(),
            f1,
            Field::Rational,
            0,
            [tp(0, 0, 1, 0, 1), tp(1, 0, 0, 1, 1)],
        )
        .unwrap();
        let target =
            TypedMap::from_terms(input, f0, Field::Rational, 0, [tp(0, 0, 3, 0, 1)]).unwrap();
        assert!(Presentation { relations }
            .verify_membership(&target, &witness)
            .unwrap());
    }
    #[test]
    fn complete_degree_two_nonmembership_separator() {
        // In Q[x,y,...], x^2 is not in (x^2-y^2,xy). At degree two, only
        // constant multiples of these homogeneous generators can contribute.
        let f0 = b('e', 1);
        let f1 = b('f', 2);
        let input = b('c', 1);
        let relations = TypedMap::from_terms(
            f1,
            f0.clone(),
            Field::Rational,
            0,
            [tp(0, 0, 2, 0, 1), tp(0, 0, 0, 2, -1), tp(0, 1, 1, 1, 1)],
        )
        .unwrap();
        let target =
            TypedMap::from_terms(input, f0, Field::Rational, 0, [tp(0, 0, 2, 0, 1)]).unwrap();
        let mut x2 = [0u16; 11];
        x2[0] = 2;
        let mut y2 = [0u16; 11];
        y2[1] = 2;
        let weights = [
            (0, Monomial(x2), ExactScalar::one(Field::Rational)),
            (0, Monomial(y2), ExactScalar::one(Field::Rational)),
        ];
        let p = Presentation { relations };
        assert!(p.verify_degree_separator(&target, 2, &weights).unwrap());
        assert!(!p
            .verify_degree_separator(&target, 2, &weights[1..])
            .unwrap());
        let mut z3 = [0u16; 11];
        z3[2] = 3;
        let z3_target = TypedMap::from_terms(
            b('c', 1),
            b('e', 1),
            Field::Rational,
            0,
            [MapTerm {
                key: TermKey {
                    row: 0,
                    col: 0,
                    monomial: Monomial(z3),
                },
                coefficient: ExactScalar::one(Field::Rational),
            }],
        )
        .unwrap();
        assert!(p
            .verify_degree_separator(
                &z3_target,
                3,
                &[(0, Monomial(z3), ExactScalar::one(Field::Rational))],
            )
            .unwrap());
        let x3_target = TypedMap::from_terms(
            b('c', 1),
            b('e', 1),
            Field::Rational,
            0,
            [tp(0, 0, 3, 0, 1)],
        )
        .unwrap();
        let mut x3 = [0u16; 11];
        x3[0] = 3;
        assert!(!p
            .verify_degree_separator(
                &x3_target,
                3,
                &[(0, Monomial(x3), ExactScalar::one(Field::Rational))],
            )
            .unwrap());
    }

    #[test]
    fn two_component_degree_three_separator_covers_all_multipliers() {
        // Two coupled relation columns in a rank-two free target. The
        // functional is supported on both components, not a scalar ideal.
        let f0 = b('e', 2);
        let f1 = b('f', 2);
        let input = b('c', 1);
        let relations = TypedMap::from_terms(
            f1,
            f0.clone(),
            Field::Rational,
            0,
            [
                tp(0, 0, 2, 0, 1),
                tp(1, 0, 0, 2, 1),
                tp(0, 1, 1, 1, 1),
                tp(1, 1, 1, 1, -1),
            ],
        )
        .unwrap();
        let mut x2z = [0u16; 11];
        x2z[0] = 2;
        x2z[2] = 1;
        let mut y2z = [0u16; 11];
        y2z[1] = 2;
        y2z[2] = 1;
        let mut xyz = [0u16; 11];
        xyz[0] = 1;
        xyz[1] = 1;
        xyz[2] = 1;
        let target = TypedMap::from_terms(
            input,
            f0,
            Field::Rational,
            0,
            [MapTerm {
                key: TermKey {
                    row: 0,
                    col: 0,
                    monomial: Monomial(x2z),
                },
                coefficient: ExactScalar::one(Field::Rational),
            }],
        )
        .unwrap();
        let weights = [
            (0, Monomial(x2z), ExactScalar::one(Field::Rational)),
            (1, Monomial(y2z), ExactScalar::one(Field::Rational).negate()),
            (0, Monomial(xyz), ExactScalar::one(Field::Rational)),
            (1, Monomial(xyz), ExactScalar::one(Field::Rational)),
        ];
        let p = Presentation { relations };
        assert!(p.verify_degree_separator(&target, 3, &weights).unwrap());
        assert!(!p
            .verify_degree_separator(&target, 3, &weights[..1])
            .unwrap());
    }
    #[test]
    fn exact_rank_one_factorization_and_minor() {
        let a = b('a', 2);
        let middle = b('b', 1);
        let c = b('c', 3);
        let left = TypedMap::from_terms(
            middle.clone(),
            c.clone(),
            Field::Rational,
            0,
            [t(0, 0, 1), t(1, 0, 2)],
        )
        .unwrap();
        let right = TypedMap::from_terms(
            a.clone(),
            middle,
            Field::Rational,
            0,
            [t(0, 0, 1), t(0, 1, 2)],
        )
        .unwrap();
        let target = TypedMap::from_terms(
            a.clone(),
            c.clone(),
            Field::Rational,
            0,
            [t(0, 0, 1), t(0, 1, 2), t(1, 0, 2), t(1, 1, 4)],
        )
        .unwrap();
        assert!(verify_constant_rank_certificate(&target, &left, &right, &[0], &[0]).unwrap());
        assert!(!verify_constant_rank_certificate(&target, &left, &right, &[2], &[0]).unwrap());
        let mutated = TypedMap::from_terms(
            a,
            c,
            Field::Rational,
            0,
            [t(0, 0, 1), t(0, 1, 2), t(1, 0, 2), t(1, 1, 4), t(2, 0, 1)],
        )
        .unwrap();
        assert!(!verify_constant_rank_certificate(&mutated, &left, &right, &[0], &[0]).unwrap());
    }
}
