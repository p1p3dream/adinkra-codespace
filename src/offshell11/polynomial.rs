//! Checked eleven-variable monomials and canonical sparse polynomials.
use crate::offshell11::scalar::{ExactScalar, Field, ScalarError};
use std::cmp::Ordering;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct Monomial(pub [u16; 11]);
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum PolynomialError {
    ExponentOverflow,
    FieldMismatch,
    ResourceLimit,
    Scalar(ScalarError),
}
impl From<ScalarError> for PolynomialError {
    fn from(e: ScalarError) -> Self {
        Self::Scalar(e)
    }
}

impl Monomial {
    pub fn constant() -> Self {
        Self([0; 11])
    }
    pub fn variable(axis: usize) -> Option<Self> {
        if axis >= 11 {
            return None;
        }
        let mut x = [0; 11];
        x[axis] = 1;
        Some(Self(x))
    }
    pub fn checked_from_u32(x: [u32; 11]) -> Result<Self, PolynomialError> {
        let mut y = [0u16; 11];
        for i in 0..11 {
            y[i] = u16::try_from(x[i]).map_err(|_| PolynomialError::ExponentOverflow)?;
        }
        Ok(Self(y))
    }
    pub fn checked_multiply(&self, other: &Self) -> Result<Self, PolynomialError> {
        let mut out = [0u16; 11];
        for i in 0..11 {
            out[i] = self.0[i]
                .checked_add(other.0[i])
                .ok_or(PolynomialError::ExponentOverflow)?;
        }
        Ok(Self(out))
    }
    pub fn total_degree(&self) -> u32 {
        self.0.iter().map(|&x| u32::from(x)).sum()
    }
}
impl Ord for Monomial {
    fn cmp(&self, other: &Self) -> Ordering {
        self.total_degree()
            .cmp(&other.total_degree())
            .then_with(|| {
                for i in (0..11).rev() {
                    let c = other.0[i].cmp(&self.0[i]);
                    if c != Ordering::Equal {
                        return c;
                    }
                }
                Ordering::Equal
            })
    }
}
impl PartialOrd for Monomial {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Polynomial {
    pub field: Field,
    terms: BTreeMap<Monomial, ExactScalar>,
}
impl Polynomial {
    /// Monic generator of the mostly-plus null cone: p0^2-sum(p_i^2).
    pub fn null_quadratic(field: Field) -> Self {
        let mut out = Self::zero(field);
        let mut exponent = [0u16; 11];
        for axis in 0..11 {
            exponent[axis] = 2;
            out.insert(
                Monomial(exponent),
                if axis == 0 {
                    ExactScalar::one(field)
                } else {
                    ExactScalar::one(field).negate()
                },
            )
            .expect("same field");
            exponent[axis] = 0;
        }
        out
    }
    /// Division by the monic null quadratic under the declared grevlex order.
    /// The returned quotient is an explicit ideal-membership witness for a zero remainder.
    pub fn divide_by_null_quadratic(&self) -> Result<(Self, Self), PolynomialError> {
        let mut work = self.clone();
        let mut quotient = Self::zero(self.field);
        let mut remainder = Self::zero(self.field);
        let mut steps = 0usize;
        while let Some((m, c)) = work.terms.iter().next_back().map(|(m, c)| (*m, c.clone())) {
            steps += 1;
            if steps > 100_000 || work.terms.len() > 100_000 {
                return Err(PolynomialError::ResourceLimit);
            }
            work.terms.remove(&m);
            if m.0[0] < 2 {
                remainder.insert(m, c)?;
                continue;
            }
            let mut base = m.0;
            base[0] -= 2;
            quotient.insert(Monomial(base), c.clone())?;
            // The leading p0^2 term was removed. Add the ten lower terms.
            for axis in 1..11 {
                let mut shifted = base;
                shifted[axis] = shifted[axis]
                    .checked_add(2)
                    .ok_or(PolynomialError::ExponentOverflow)?;
                work.insert(Monomial(shifted), c.clone())?;
            }
        }
        Ok((quotient, remainder))
    }
    pub fn add(&self, rhs: &Self) -> Result<Self, PolynomialError> {
        if self.field != rhs.field {
            return Err(PolynomialError::FieldMismatch);
        }
        let mut out = self.clone();
        for (m, c) in &rhs.terms {
            out.insert(*m, c.clone())?;
        }
        Ok(out)
    }
    pub fn is_null_normal_form(&self) -> bool {
        self.terms.keys().all(|m| m.0[0] < 2)
    }
    pub fn verify_null_division(
        &self,
        quotient: &Self,
        remainder: &Self,
    ) -> Result<bool, PolynomialError> {
        if self.field != quotient.field || self.field != remainder.field {
            return Err(PolynomialError::FieldMismatch);
        }
        if !remainder.is_null_normal_form() {
            return Ok(false);
        }
        Ok(Self::null_quadratic(self.field)
            .multiply(quotient)?
            .add(remainder)?
            == *self)
    }
    pub fn zero(field: Field) -> Self {
        Self {
            field,
            terms: BTreeMap::new(),
        }
    }
    pub fn insert(&mut self, m: Monomial, c: ExactScalar) -> Result<(), PolynomialError> {
        c.validate()?;
        if c.field() != self.field {
            return Err(PolynomialError::FieldMismatch);
        }
        if c.is_zero() {
            return Ok(());
        }
        let value = match self.terms.remove(&m) {
            Some(old) => old.add(&c)?,
            None => c,
        };
        if !value.is_zero() {
            self.terms.insert(m, value);
        }
        Ok(())
    }
    pub fn terms(&self) -> impl Iterator<Item = (&Monomial, &ExactScalar)> {
        self.terms.iter()
    }
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }
    pub fn multiply(&self, rhs: &Self) -> Result<Self, PolynomialError> {
        if self.field != rhs.field {
            return Err(PolynomialError::FieldMismatch);
        }
        let mut out = Self::zero(self.field);
        for (a, x) in &self.terms {
            for (b, y) in &rhs.terms {
                out.insert(a.checked_multiply(b)?, x.multiply(y)?)?;
            }
        }
        Ok(out)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;
    fn q(n: i64) -> ExactScalar {
        ExactScalar::rational(BigInt::from(n), BigInt::from(1)).unwrap()
    }
    #[test]
    fn checked_exponent_and_grevlex() {
        let x = Monomial::variable(0).unwrap();
        let y = Monomial::variable(1).unwrap();
        assert!(x > y);
        assert_eq!(x.checked_multiply(&y).unwrap().total_degree(), 2);
        assert_eq!(
            Monomial::checked_from_u32([65536, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
            Err(PolynomialError::ExponentOverflow)
        );
    }
    #[test]
    fn polynomial_product_uses_checked_monomials() {
        let x = Monomial::variable(0).unwrap();
        let y = Monomial::variable(1).unwrap();
        let mut a = Polynomial::zero(Field::Rational);
        let mut b = Polynomial::zero(Field::Rational);
        a.insert(x, q(2)).unwrap();
        b.insert(y, q(3)).unwrap();
        let product = a.multiply(&b).unwrap();
        assert_eq!(product.terms().next().unwrap().1.canonical_text(), "Q:6/1");
    }
    #[test]
    fn cancellation_is_canonical() {
        let mut p = Polynomial::zero(Field::Rational);
        let x = Monomial::variable(0).unwrap();
        p.insert(x, q(2)).unwrap();
        p.insert(x, q(-2)).unwrap();
        assert!(p.is_zero());
    }
    #[test]
    fn null_quadratic_division_has_exact_witness_and_normal_form() {
        let g = Polynomial::null_quadratic(Field::Rational);
        let (q, r) = g.divide_by_null_quadratic().unwrap();
        assert!(r.is_zero());
        assert_eq!(q.terms().next().unwrap().1.canonical_text(), "Q:1/1");
        assert!(g.verify_null_division(&q, &r).unwrap());
        let x = Monomial::variable(0).unwrap();
        let mut p = Polynomial::zero(Field::Rational);
        p.insert(
            x.checked_multiply(&x)
                .unwrap()
                .checked_multiply(&x)
                .unwrap(),
            ExactScalar::one(Field::Rational),
        )
        .unwrap();
        let (q, r) = p.divide_by_null_quadratic().unwrap();
        assert!(r.is_null_normal_form());
        assert!(p.verify_null_division(&q, &r).unwrap());
        assert!(!r.is_zero());
        assert!(!p
            .verify_null_division(&q, &Polynomial::zero(Field::Rational))
            .unwrap());
    }
    #[test]
    fn deterministic_low_degree_null_division_controls() {
        let mut state = 17u64;
        for _ in 0..100 {
            let mut p = Polynomial::zero(Field::Rational);
            for _ in 0..12 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let a = (state % 11) as usize;
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let b = (state % 11) as usize;
                let mut exponent = [0u16; 11];
                exponent[a] += 1;
                exponent[b] += 1;
                let sign = if (state >> 8) & 1 == 0 { 1 } else { -1 };
                p.insert(Monomial(exponent), q(sign)).unwrap();
            }
            let (quotient, remainder) = p.divide_by_null_quadratic().unwrap();
            assert!(p.verify_null_division(&quotient, &remainder).unwrap());
            assert!(remainder.is_null_normal_form());
        }
        let mut complex = Polynomial::zero(Field::Gaussian);
        let x = Monomial::variable(0).unwrap();
        complex
            .insert(
                x.checked_multiply(&x).unwrap(),
                ExactScalar::one(Field::Gaussian),
            )
            .unwrap();
        let (q, r) = complex.divide_by_null_quadratic().unwrap();
        assert!(complex.verify_null_division(&q, &r).unwrap());
    }
}
