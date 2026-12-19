//! Small exact typed-map reference. Production streaming is not implemented here.
use crate::offshell11::polynomial::{Monomial, Polynomial, PolynomialError};
use crate::offshell11::scalar::{ExactScalar, Field, ScalarError};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Basis {
    pub hash: String,
    pub dimension: u64,
}
impl Basis {
    pub fn new(hash: impl Into<String>, dimension: u64) -> Result<Self, MapError> {
        let hash = hash.into();
        if hash.len() != 64
            || !hash
                .bytes()
                .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
        {
            return Err(MapError::InvalidBasisHash);
        }
        Ok(Self { hash, dimension })
    }
}
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct TermKey {
    pub row: u64,
    pub col: u64,
    pub monomial: Monomial,
}
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MapTerm {
    pub key: TermKey,
    pub coefficient: ExactScalar,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Ideal {
    None,
    NullConeUnreduced,
}
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MapError {
    InvalidEncoding,
    ResourceLimit,
    InvalidBasisHash,
    InvalidParity,
    OutOfBounds,
    BasisMismatch,
    RingMismatch,
    ParityMismatch,
    Polynomial(PolynomialError),
    Scalar(ScalarError),
}
impl From<ScalarError> for MapError {
    fn from(e: ScalarError) -> Self {
        Self::Scalar(e)
    }
}
impl From<PolynomialError> for MapError {
    fn from(e: PolynomialError) -> Self {
        Self::Polynomial(e)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct TypedMap {
    pub domain: Basis,
    pub codomain: Basis,
    pub field: Field,
    pub ideal: Ideal,
    pub parity: u8,
    terms: BTreeMap<TermKey, ExactScalar>,
}
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MapEnvelope {
    pub map: TypedMap,
    pub degree_shift: i32,
    pub normalization_id: String,
}
impl MapEnvelope {
    pub fn new(
        map: TypedMap,
        degree_shift: i32,
        normalization_id: impl Into<String>,
    ) -> Result<Self, MapError> {
        let normalization_id = normalization_id.into();
        if normalization_id.is_empty()
            || normalization_id.len() > 128
            || !normalization_id
                .bytes()
                .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
        {
            return Err(MapError::InvalidEncoding);
        }
        Ok(Self {
            map,
            degree_shift,
            normalization_id,
        })
    }
    /// Compose typed maps and add grading shifts exactly. The output
    /// normalization name is explicit because a composition is a new map.
    pub fn compose(
        &self,
        rhs: &Self,
        normalization_id: impl Into<String>,
    ) -> Result<Self, MapError> {
        let degree_shift = self
            .degree_shift
            .checked_add(rhs.degree_shift)
            .ok_or(MapError::InvalidEncoding)?;
        Self::new(self.map.compose(&rhs.map)?, degree_shift, normalization_id)
    }
    pub fn canonical_json(&self) -> String {
        let map: serde_json::Value =
            serde_json::from_str(&self.map.canonical_json()).expect("canonical map JSON");
        serde_json::json!({"schema":"offshell11-map-envelope-v1","degree_shift":self.degree_shift,
            "normalization_id":self.normalization_id,"map":map})
        .to_string()
    }
    pub fn content_hash(&self) -> String {
        format!("{:x}", Sha256::digest(self.canonical_json().as_bytes()))
    }
    pub fn from_canonical_json(input: &str) -> Result<Self, MapError> {
        if input.len() > 1_000_000 {
            return Err(MapError::ResourceLimit);
        }
        let value: serde_json::Value =
            serde_json::from_str(input).map_err(|_| MapError::InvalidEncoding)?;
        let obj = value.as_object().ok_or(MapError::InvalidEncoding)?;
        if obj.get("schema").and_then(|x| x.as_str()) != Some("offshell11-map-envelope-v1") {
            return Err(MapError::InvalidEncoding);
        }
        let degree_shift = obj
            .get("degree_shift")
            .and_then(|x| x.as_i64())
            .ok_or(MapError::InvalidEncoding)?;
        let degree_shift = i32::try_from(degree_shift).map_err(|_| MapError::InvalidEncoding)?;
        let normalization_id = obj
            .get("normalization_id")
            .and_then(|x| x.as_str())
            .ok_or(MapError::InvalidEncoding)?;
        let map = obj.get("map").ok_or(MapError::InvalidEncoding)?;
        let map = TypedMap::from_canonical_json(&map.to_string())?;
        let result = Self::new(map, degree_shift, normalization_id)?;
        if result.canonical_json() != input {
            return Err(MapError::InvalidEncoding);
        }
        Ok(result)
    }
}
impl TypedMap {
    /// Entrywise normal form with an explicit quotient witness. The returned
    /// maps stay in the unreduced ring; callers must verify before using them.
    pub fn divide_by_null_quadratic(&self) -> Result<(Self, Self), MapError> {
        let mut groups: BTreeMap<(u64, u64), Polynomial> = BTreeMap::new();
        for (key, coefficient) in &self.terms {
            groups
                .entry((key.row, key.col))
                .or_insert_with(|| Polynomial::zero(self.field))
                .insert(key.monomial, coefficient.clone())?;
        }
        let mut witness = Self::zero_over(
            self.domain.clone(),
            self.codomain.clone(),
            self.field,
            self.ideal,
            self.parity,
        )?;
        let mut remainder = witness.clone();
        for ((row, col), polynomial) in groups {
            let (q, r) = polynomial.divide_by_null_quadratic()?;
            for (m, c) in q.terms() {
                witness.insert(
                    TermKey {
                        row,
                        col,
                        monomial: *m,
                    },
                    c.clone(),
                )?;
            }
            for (m, c) in r.terms() {
                remainder.insert(
                    TermKey {
                        row,
                        col,
                        monomial: *m,
                    },
                    c.clone(),
                )?;
            }
        }
        Ok((witness, remainder))
    }
    pub fn verify_null_division(&self, witness: &Self, remainder: &Self) -> Result<bool, MapError> {
        if self.domain != witness.domain
            || self.domain != remainder.domain
            || self.codomain != witness.codomain
            || self.codomain != remainder.codomain
        {
            return Err(MapError::BasisMismatch);
        }
        if self.field != witness.field
            || self.field != remainder.field
            || self.ideal != witness.ideal
            || self.ideal != remainder.ideal
        {
            return Err(MapError::RingMismatch);
        }
        if self.parity != witness.parity || self.parity != remainder.parity {
            return Err(MapError::ParityMismatch);
        }
        let collect = |map: &Self| -> Result<BTreeMap<(u64, u64), Polynomial>, MapError> {
            let mut groups = BTreeMap::new();
            for (key, c) in &map.terms {
                groups
                    .entry((key.row, key.col))
                    .or_insert_with(|| Polynomial::zero(map.field))
                    .insert(key.monomial, c.clone())?;
            }
            Ok(groups)
        };
        let source = collect(self)?;
        let quotients = collect(witness)?;
        let remainders = collect(remainder)?;
        let mut positions = std::collections::BTreeSet::new();
        positions.extend(source.keys().copied());
        positions.extend(quotients.keys().copied());
        positions.extend(remainders.keys().copied());
        for position in positions {
            let zero = Polynomial::zero(self.field);
            let p = source.get(&position).unwrap_or(&zero);
            let q = quotients.get(&position).unwrap_or(&zero);
            let r = remainders.get(&position).unwrap_or(&zero);
            if !p.verify_null_division(q, r)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// Strict small-fixture importer. Large maps require the planned streaming format.
    pub fn from_canonical_json(input: &str) -> Result<Self, MapError> {
        if input.len() > 1_000_000 {
            return Err(MapError::ResourceLimit);
        }
        let value: serde_json::Value =
            serde_json::from_str(input).map_err(|_| MapError::InvalidEncoding)?;
        let obj = value.as_object().ok_or(MapError::InvalidEncoding)?;
        let string = |key: &str| -> Result<&str, MapError> {
            obj.get(key)
                .and_then(|x| x.as_str())
                .ok_or(MapError::InvalidEncoding)
        };
        if string("schema")? != "offshell11-typed-map-fixture-v1" {
            return Err(MapError::InvalidEncoding);
        }
        let domain = Basis::new(
            string("domain_hash")?,
            string("domain_dimension")?
                .parse::<u64>()
                .map_err(|_| MapError::InvalidEncoding)?,
        )?;
        let codomain = Basis::new(
            string("codomain_hash")?,
            string("codomain_dimension")?
                .parse::<u64>()
                .map_err(|_| MapError::InvalidEncoding)?,
        )?;
        let field = match string("field")? {
            "Q" => Field::Rational,
            "Q(i)" => Field::Gaussian,
            _ => return Err(MapError::InvalidEncoding),
        };
        let ideal = match string("ideal")? {
            "none" => Ideal::None,
            "p2_null_cone_unreduced" => Ideal::NullConeUnreduced,
            _ => return Err(MapError::InvalidEncoding),
        };
        let parity = obj
            .get("parity")
            .and_then(|x| x.as_u64())
            .ok_or(MapError::InvalidEncoding)?;
        let parity = u8::try_from(parity).map_err(|_| MapError::InvalidParity)?;
        let entries = obj
            .get("terms")
            .and_then(|x| x.as_array())
            .ok_or(MapError::InvalidEncoding)?;
        let mut out = Self::zero_over(domain, codomain, field, ideal, parity)?;
        for entry in entries {
            let t = entry.as_object().ok_or(MapError::InvalidEncoding)?;
            let number = |key: &str| -> Result<u64, MapError> {
                t.get(key)
                    .and_then(|x| x.as_str())
                    .ok_or(MapError::InvalidEncoding)?
                    .parse::<u64>()
                    .map_err(|_| MapError::InvalidEncoding)
            };
            let exponents = t
                .get("exponents")
                .and_then(|x| x.as_array())
                .ok_or(MapError::InvalidEncoding)?;
            if exponents.len() != 11 {
                return Err(MapError::InvalidEncoding);
            }
            let mut exp = [0u16; 11];
            for (slot, val) in exp.iter_mut().zip(exponents) {
                *slot = u16::try_from(val.as_u64().ok_or(MapError::InvalidEncoding)?)
                    .map_err(|_| MapError::Polynomial(PolynomialError::ExponentOverflow))?;
            }
            let coefficient = ExactScalar::from_canonical_text(
                t.get("coefficient")
                    .and_then(|x| x.as_str())
                    .ok_or(MapError::InvalidEncoding)?,
            )?;
            out.insert(
                TermKey {
                    row: number("row")?,
                    col: number("col")?,
                    monomial: Monomial(exp),
                },
                coefficient,
            )?;
        }
        if out.canonical_json() != input {
            return Err(MapError::InvalidEncoding);
        }
        Ok(out)
    }
    pub fn zero(
        domain: Basis,
        codomain: Basis,
        field: Field,
        parity: u8,
    ) -> Result<Self, MapError> {
        Self::zero_over(domain, codomain, field, Ideal::None, parity)
    }
    pub fn zero_over(
        domain: Basis,
        codomain: Basis,
        field: Field,
        ideal: Ideal,
        parity: u8,
    ) -> Result<Self, MapError> {
        if parity > 1 {
            return Err(MapError::InvalidParity);
        }
        Ok(Self {
            domain,
            codomain,
            field,
            ideal,
            parity,
            terms: BTreeMap::new(),
        })
    }
    pub fn insert(&mut self, key: TermKey, coefficient: ExactScalar) -> Result<(), MapError> {
        if key.row >= self.codomain.dimension || key.col >= self.domain.dimension {
            return Err(MapError::OutOfBounds);
        }
        coefficient.validate()?;
        if coefficient.field() != self.field {
            return Err(MapError::RingMismatch);
        }
        if coefficient.is_zero() {
            return Ok(());
        }
        let value = match self.terms.remove(&key) {
            Some(old) => old.add(&coefficient)?,
            None => coefficient,
        };
        if !value.is_zero() {
            self.terms.insert(key, value);
        }
        Ok(())
    }
    pub fn from_terms(
        domain: Basis,
        codomain: Basis,
        field: Field,
        parity: u8,
        terms: impl IntoIterator<Item = MapTerm>,
    ) -> Result<Self, MapError> {
        Self::from_terms_over(domain, codomain, field, Ideal::None, parity, terms)
    }
    pub fn from_terms_over(
        domain: Basis,
        codomain: Basis,
        field: Field,
        ideal: Ideal,
        parity: u8,
        terms: impl IntoIterator<Item = MapTerm>,
    ) -> Result<Self, MapError> {
        let mut out = Self::zero_over(domain, codomain, field, ideal, parity)?;
        for t in terms {
            out.insert(t.key, t.coefficient)?;
        }
        Ok(out)
    }
    pub fn terms(&self) -> impl Iterator<Item = (&TermKey, &ExactScalar)> {
        self.terms.iter()
    }
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }
    pub fn add(&self, rhs: &Self) -> Result<Self, MapError> {
        if self.domain != rhs.domain || self.codomain != rhs.codomain {
            return Err(MapError::BasisMismatch);
        }
        if self.field != rhs.field || self.ideal != rhs.ideal {
            return Err(MapError::RingMismatch);
        }
        if self.parity != rhs.parity {
            return Err(MapError::ParityMismatch);
        }
        let mut out = self.clone();
        for (k, v) in &rhs.terms {
            out.insert(k.clone(), v.clone())?;
        }
        Ok(out)
    }
    /// Compute self after rhs. The middle basis hash is checked even when dimensions agree.
    pub fn compose(&self, rhs: &Self) -> Result<Self, MapError> {
        if rhs.codomain != self.domain {
            return Err(MapError::BasisMismatch);
        }
        if rhs.field != self.field || rhs.ideal != self.ideal {
            return Err(MapError::RingMismatch);
        }
        let mut out = Self::zero_over(
            rhs.domain.clone(),
            self.codomain.clone(),
            self.field,
            self.ideal,
            (self.parity + rhs.parity) % 2,
        )?;
        let mut by_col: BTreeMap<u64, Vec<(&TermKey, &ExactScalar)>> = BTreeMap::new();
        for (k, v) in &self.terms {
            by_col.entry(k.col).or_default().push((k, v));
        }
        for (b, y) in &rhs.terms {
            if let Some(list) = by_col.get(&b.row) {
                for (a, x) in list {
                    out.insert(
                        TermKey {
                            row: a.row,
                            col: b.col,
                            monomial: a.monomial.checked_multiply(&b.monomial)?,
                        },
                        x.multiply(y)?,
                    )?;
                }
            }
        }
        Ok(out)
    }
    pub fn canonical_json(&self) -> String {
        let terms: Vec<_> = self
            .terms
            .iter()
            .map(|(k, v)| {
                serde_json::json!({
            "row":k.row.to_string(),"col":k.col.to_string(),
            "exponents":k.monomial.0,"coefficient":v.canonical_text()})
            })
            .collect();
        serde_json::json!({"schema":"offshell11-typed-map-fixture-v1",
            "domain_hash":self.domain.hash,"domain_dimension":self.domain.dimension.to_string(),
            "codomain_hash":self.codomain.hash,"codomain_dimension":self.codomain.dimension.to_string(),
            "field":match self.field {Field::Rational=>"Q",Field::Gaussian=>"Q(i)"},
            "ideal":match self.ideal {Ideal::None=>"none",Ideal::NullConeUnreduced=>"p2_null_cone_unreduced"},
            "parity":self.parity,"terms":terms}).to_string()
    }
    pub fn content_hash(&self) -> String {
        format!("{:x}", Sha256::digest(self.canonical_json().as_bytes()))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;
    fn basis(c: char, n: u64) -> Basis {
        Basis::new(c.to_string().repeat(64), n).unwrap()
    }
    fn q(n: i64) -> ExactScalar {
        ExactScalar::rational(BigInt::from(n), BigInt::from(1)).unwrap()
    }
    fn term(row: u64, col: u64, m: Monomial, n: i64) -> MapTerm {
        MapTerm {
            key: TermKey {
                row,
                col,
                monomial: m,
            },
            coefficient: q(n),
        }
    }
    #[test]
    fn composition_and_cancellation() {
        let a = basis('a', 2);
        let b = basis('b', 2);
        let c = basis('c', 1);
        let x = Monomial::variable(0).unwrap();
        let y = Monomial::variable(1).unwrap();
        let left = TypedMap::from_terms(
            b.clone(),
            c.clone(),
            Field::Rational,
            0,
            [term(0, 0, x, 2), term(0, 1, y, 3)],
        )
        .unwrap();
        let right = TypedMap::from_terms(
            a.clone(),
            b.clone(),
            Field::Rational,
            0,
            [term(0, 0, y, 3), term(1, 0, x, -2)],
        )
        .unwrap();
        assert!(left.compose(&right).unwrap().is_zero());
        assert_eq!(
            left.compose(&right).unwrap().canonical_json(),
            left.compose(&right).unwrap().canonical_json()
        );
    }
    #[test]
    fn same_dimension_wrong_basis_rejected() {
        let a = basis('a', 1);
        let b = basis('b', 1);
        let c = basis('c', 1);
        let left = TypedMap::zero(b, c.clone(), Field::Rational, 0).unwrap();
        let right = TypedMap::zero(a, c, Field::Rational, 0).unwrap();
        assert_eq!(left.compose(&right), Err(MapError::BasisMismatch));
    }
    #[test]
    fn auxiliary_old_closure_block_rejects_wrong_factor() {
        let old = basis('a', 2);
        let auxiliary = basis('b', 2);
        let q = TypedMap::zero(old.clone(), old.clone(), Field::Rational, 1).unwrap();
        let m = TypedMap::zero(old.clone(), auxiliary.clone(), Field::Rational, 1).unwrap();
        let n = TypedMap::zero(auxiliary.clone(), auxiliary.clone(), Field::Rational, 1).unwrap();
        let corrected_ao = m.compose(&q).unwrap().add(&n.compose(&m).unwrap()).unwrap();
        assert_eq!(corrected_ao.domain, old);
        assert_eq!(corrected_ao.codomain, auxiliary);
        assert_eq!(corrected_ao.parity, 0);
        assert_eq!(n.compose(&q), Err(MapError::BasisMismatch));
    }
    #[test]
    fn envelope_composition_adds_shift_and_rejects_overflow() {
        let a = basis('a', 1);
        let b = basis('b', 1);
        let c = basis('c', 1);
        let left = MapEnvelope::new(
            TypedMap::zero(b.clone(), c, Field::Rational, 1).unwrap(),
            2,
            "left_map",
        )
        .unwrap();
        let right = MapEnvelope::new(
            TypedMap::zero(a, b, Field::Rational, 1).unwrap(),
            3,
            "right_map",
        )
        .unwrap();
        let result = left.compose(&right, "product_map").unwrap();
        assert_eq!(result.degree_shift, 5);
        assert_eq!(result.map.parity, 0);
        assert_eq!(result.normalization_id, "product_map");
        let overflow = MapEnvelope::new(right.map.clone(), i32::MAX, "right_map").unwrap();
        assert_eq!(
            left.compose(&overflow, "overflow"),
            Err(MapError::InvalidEncoding)
        );
    }
    #[test]
    fn checks_bounds_and_exponent_overflow() {
        let a = basis('a', 1);
        let b = basis('b', 1);
        let mut m = TypedMap::zero(a, b, Field::Rational, 0).unwrap();
        assert_eq!(
            m.insert(
                TermKey {
                    row: 1,
                    col: 0,
                    monomial: Monomial::constant()
                },
                q(1)
            ),
            Err(MapError::OutOfBounds)
        );
        let big = Monomial([u16::MAX; 11]);
        let one = Monomial::variable(0).unwrap();
        assert_eq!(
            big.checked_multiply(&one),
            Err(PolynomialError::ExponentOverflow)
        );
    }
    #[test]
    fn serialization_is_canonical_across_input_order() {
        let a = basis('a', 2);
        let b = basis('b', 2);
        let x = Monomial::variable(0).unwrap();
        let y = Monomial::variable(1).unwrap();
        let first = TypedMap::from_terms(
            a.clone(),
            b.clone(),
            Field::Rational,
            0,
            [term(1, 0, y, 3), term(0, 1, x, 5)],
        )
        .unwrap();
        let second = TypedMap::from_terms(
            a,
            b,
            Field::Rational,
            0,
            [term(0, 1, x, 5), term(1, 0, y, 3)],
        )
        .unwrap();
        assert_eq!(first.canonical_json(), second.canonical_json());
        assert!(first.canonical_json().contains("\"coefficient\":\"Q:5/1\""));
        assert_eq!(first.add(&second).unwrap().terms().count(), 2);
    }
    #[test]
    fn parity_and_bad_hash_fail_closed() {
        let a = basis('a', 1);
        let even = TypedMap::zero(a.clone(), a.clone(), Field::Rational, 0).unwrap();
        let odd = TypedMap::zero(a.clone(), a, Field::Rational, 1).unwrap();
        assert_eq!(even.add(&odd), Err(MapError::ParityMismatch));
        assert_eq!(
            Basis::new("not-a-sha256", 1),
            Err(MapError::InvalidBasisHash)
        );
    }
    #[test]
    fn null_cone_ring_is_not_silently_interchanged_or_reduced() {
        let a = basis('a', 1);
        let x = Monomial::variable(0).unwrap();
        let polynomial =
            TypedMap::from_terms(a.clone(), a.clone(), Field::Rational, 0, [term(0, 0, x, 1)])
                .unwrap();
        let quotient = TypedMap::from_terms_over(
            a.clone(),
            a,
            Field::Rational,
            Ideal::NullConeUnreduced,
            0,
            [term(0, 0, x, 1)],
        )
        .unwrap();
        assert_eq!(polynomial.compose(&quotient), Err(MapError::RingMismatch));
        assert!(!quotient.is_zero());
    }
    #[test]
    fn map_null_division_exports_checked_witness() {
        let basis = basis('a', 1);
        let g = Polynomial::null_quadratic(Field::Rational);
        let terms: Vec<_> = g
            .terms()
            .map(|(m, c)| MapTerm {
                key: TermKey {
                    row: 0,
                    col: 0,
                    monomial: *m,
                },
                coefficient: c.clone(),
            })
            .collect();
        let source = TypedMap::from_terms_over(
            basis.clone(),
            basis,
            Field::Rational,
            Ideal::NullConeUnreduced,
            0,
            terms,
        )
        .unwrap();
        let (witness, remainder) = source.divide_by_null_quadratic().unwrap();
        assert!(remainder.is_zero());
        assert!(source.verify_null_division(&witness, &remainder).unwrap());
        let bad = TypedMap::zero_over(
            source.domain.clone(),
            source.codomain.clone(),
            Field::Rational,
            Ideal::NullConeUnreduced,
            0,
        )
        .unwrap();
        assert!(!source.verify_null_division(&bad, &remainder).unwrap());
        assert!(!source.is_zero());
    }
    #[test]
    fn strict_fixture_roundtrip_and_corruption_controls() {
        let a = basis('a', 2);
        let b = basis('b', 2);
        let map = TypedMap::from_terms(
            a,
            b,
            Field::Rational,
            1,
            [
                term(1, 0, Monomial::variable(0).unwrap(), 3),
                term(0, 1, Monomial::variable(1).unwrap(), -2),
            ],
        )
        .unwrap();
        let fixture = map.canonical_json();
        assert_eq!(TypedMap::from_canonical_json(&fixture).unwrap(), map);
        assert_eq!(
            TypedMap::from_canonical_json(&fixture)
                .unwrap()
                .content_hash(),
            map.content_hash()
        );
        assert_eq!(map.content_hash().len(), 64);
        let wrong_ring = fixture.replace("\"field\":\"Q\"", "\"field\":\"Q(i)\"");
        assert_eq!(
            TypedMap::from_canonical_json(&wrong_ring),
            Err(MapError::RingMismatch)
        );
        let noncanonical = fixture.replace("Q:3/1", "Q:6/2");
        assert_eq!(
            TypedMap::from_canonical_json(&noncanonical),
            Err(MapError::Scalar(ScalarError::InvalidEncoding))
        );
        let duplicate = fixture.replace("\"terms\":[", "\"terms\":[{\"row\":\"0\"},");
        assert_eq!(
            TypedMap::from_canonical_json(&duplicate),
            Err(MapError::InvalidEncoding)
        );
        let overlong = "x".repeat(1_000_001);
        assert_eq!(
            TypedMap::from_canonical_json(&overlong),
            Err(MapError::ResourceLimit)
        );
    }
    #[test]
    fn envelope_hash_binds_grading_and_normalization() {
        let a = basis('a', 1);
        let map = TypedMap::from_terms(
            a.clone(),
            a,
            Field::Rational,
            0,
            [term(0, 0, Monomial::constant(), 1)],
        )
        .unwrap();
        let raw = MapEnvelope::new(map.clone(), 0, "literal_entries").unwrap();
        let shifted = MapEnvelope::new(map.clone(), 1, "literal_entries").unwrap();
        let labeled = MapEnvelope::new(map, 0, "raw_six_fb_numerator").unwrap();
        assert_ne!(raw.content_hash(), shifted.content_hash());
        assert_ne!(raw.content_hash(), labeled.content_hash());
        assert_eq!(
            MapEnvelope::from_canonical_json(&raw.canonical_json()).unwrap(),
            raw
        );
        assert_eq!(
            MapEnvelope::new(raw.map.clone(), 0, "bad label"),
            Err(MapError::InvalidEncoding)
        );
    }
}
