//! Canonical exact coefficients for the isolated off-shell reference harness.
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum Field {
    Rational,
    Gaussian,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ExactScalar {
    field: Field,
    re: BigRational,
    im: BigRational,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ScalarError {
    ZeroDenominator,
    ZeroInverse,
    FieldMismatch,
    NonrealRational,
    InvalidEncoding,
}

impl ExactScalar {
    pub fn from_canonical_text(input: &str) -> Result<Self, ScalarError> {
        fn rational(s: &str) -> Result<BigRational, ScalarError> {
            let (numerator, denominator) = s.split_once('/').ok_or(ScalarError::InvalidEncoding)?;
            if numerator.is_empty() || denominator.is_empty() {
                return Err(ScalarError::InvalidEncoding);
            }
            let n = numerator
                .parse::<BigInt>()
                .map_err(|_| ScalarError::InvalidEncoding)?;
            let d = denominator
                .parse::<BigInt>()
                .map_err(|_| ScalarError::InvalidEncoding)?;
            if d.is_zero() {
                return Err(ScalarError::ZeroDenominator);
            }
            let q = BigRational::new(n, d);
            if format!("{}/{}", q.numer(), q.denom()) != s {
                return Err(ScalarError::InvalidEncoding);
            }
            Ok(q)
        }
        if let Some(s) = input.strip_prefix("Q:") {
            return Ok(Self {
                field: Field::Rational,
                re: rational(s)?,
                im: BigRational::zero(),
            });
        }
        if let Some(s) = input.strip_prefix("Qi:") {
            let (re, im) = s.split_once(',').ok_or(ScalarError::InvalidEncoding)?;
            return Ok(Self::gaussian(rational(re)?, rational(im)?));
        }
        Err(ScalarError::InvalidEncoding)
    }
    pub fn rational(numerator: BigInt, denominator: BigInt) -> Result<Self, ScalarError> {
        if denominator.is_zero() {
            return Err(ScalarError::ZeroDenominator);
        }
        Ok(Self {
            field: Field::Rational,
            re: BigRational::new(numerator, denominator),
            im: BigRational::zero(),
        })
    }
    pub fn gaussian(re: BigRational, im: BigRational) -> Self {
        Self {
            field: Field::Gaussian,
            re,
            im,
        }
    }
    pub fn zero(field: Field) -> Self {
        Self {
            field,
            re: BigRational::zero(),
            im: BigRational::zero(),
        }
    }
    pub fn one(field: Field) -> Self {
        Self {
            field,
            re: BigRational::one(),
            im: BigRational::zero(),
        }
    }
    pub fn field(&self) -> Field {
        self.field
    }
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    pub fn conjugate(&self) -> Self {
        Self {
            field: self.field,
            re: self.re.clone(),
            im: -self.im.clone(),
        }
    }
    pub fn negate(&self) -> Self {
        Self {
            field: self.field,
            re: -self.re.clone(),
            im: -self.im.clone(),
        }
    }
    pub fn inverse(&self) -> Result<Self, ScalarError> {
        if self.is_zero() {
            return Err(ScalarError::ZeroInverse);
        }
        let norm = &self.re * &self.re + &self.im * &self.im;
        Ok(Self {
            field: self.field,
            re: &self.re / &norm,
            im: -&self.im / &norm,
        })
    }
    pub fn add(&self, rhs: &Self) -> Result<Self, ScalarError> {
        if self.field != rhs.field {
            return Err(ScalarError::FieldMismatch);
        }
        Ok(Self {
            field: self.field,
            re: &self.re + &rhs.re,
            im: &self.im + &rhs.im,
        })
    }
    pub fn multiply(&self, rhs: &Self) -> Result<Self, ScalarError> {
        if self.field != rhs.field {
            return Err(ScalarError::FieldMismatch);
        }
        let re = &self.re * &rhs.re - &self.im * &rhs.im;
        let im = &self.re * &rhs.im + &self.im * &rhs.re;
        Ok(Self {
            field: self.field,
            re,
            im,
        })
    }
    pub fn canonical_text(&self) -> String {
        fn rat(x: &BigRational) -> String {
            format!("{}/{}", x.numer(), x.denom())
        }
        match self.field {
            Field::Rational => format!("Q:{}", rat(&self.re)),
            Field::Gaussian => format!("Qi:{},{}", rat(&self.re), rat(&self.im)),
        }
    }
    pub fn validate(&self) -> Result<(), ScalarError> {
        if self.field == Field::Rational && !self.im.is_zero() {
            Err(ScalarError::NonrealRational)
        } else {
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rational_is_canonical_and_checks_zero_denominator() {
        let a = ExactScalar::rational(6.into(), (-8).into()).unwrap();
        assert_eq!(a.canonical_text(), "Q:-3/4");
        assert_eq!(ExactScalar::zero(Field::Rational).canonical_text(), "Q:0/1");
        assert_eq!(
            ExactScalar::rational(0.into(), (-7).into())
                .unwrap()
                .canonical_text(),
            "Q:0/1"
        );
        assert_eq!(
            ExactScalar::rational(1.into(), 0.into()),
            Err(ScalarError::ZeroDenominator)
        );
    }
    #[test]
    fn gaussian_conjugation_and_multiplication() {
        let a = ExactScalar::gaussian(
            BigRational::from_integer(2.into()),
            BigRational::from_integer(3.into()),
        );
        let p = a.multiply(&a.conjugate()).unwrap();
        assert_eq!(p.canonical_text(), "Qi:13/1,0/1");
        assert_eq!(
            a.add(&ExactScalar::one(Field::Rational)),
            Err(ScalarError::FieldMismatch)
        );
    }
    #[test]
    fn canonical_text_parser_rejects_ambiguous_scalars() {
        assert_eq!(
            ExactScalar::from_canonical_text("Q:-3/4")
                .unwrap()
                .canonical_text(),
            "Q:-3/4"
        );
        assert_eq!(
            ExactScalar::from_canonical_text("Qi:2/3,-4/5")
                .unwrap()
                .canonical_text(),
            "Qi:2/3,-4/5"
        );
        for s in ["Q:2/4", "Q:0/-1", "Q:+1/1", "Q:01/1", "Qi:1/1,0/01"] {
            assert_eq!(
                ExactScalar::from_canonical_text(s),
                Err(ScalarError::InvalidEncoding)
            );
        }
        assert_eq!(
            ExactScalar::from_canonical_text("Q:1/0"),
            Err(ScalarError::ZeroDenominator)
        );
    }
    #[test]
    fn exact_field_inverse() {
        let q = ExactScalar::rational(3.into(), (-4).into()).unwrap();
        assert_eq!(
            q.multiply(&q.inverse().unwrap()).unwrap(),
            ExactScalar::one(Field::Rational)
        );
        let z = ExactScalar::from_canonical_text("Qi:1/2,3/4").unwrap();
        assert_eq!(
            z.multiply(&z.inverse().unwrap()).unwrap(),
            ExactScalar::one(Field::Gaussian)
        );
        assert_eq!(
            ExactScalar::zero(Field::Gaussian).inverse(),
            Err(ScalarError::ZeroInverse)
        );
    }
}
