#[path = "../offshell11/mod.rs"]
mod offshell11;
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args != ["--emit-map-fixture"]
        && args != ["--emit-map-fixture-gaussian"]
        && args != ["--emit-merged-map-fixture"]
    {
        return;
    }
    use offshell11::polynomial::Monomial;
    use offshell11::scalar::{ExactScalar, Field};
    use offshell11::sparse_map::{Basis, MapEnvelope, MapTerm, TermKey, TypedMap};
    let gaussian = args == ["--emit-map-fixture-gaussian"];
    let merged = args == ["--emit-merged-map-fixture"];
    let field = if gaussian {
        Field::Gaussian
    } else {
        Field::Rational
    };
    let first = if gaussian {
        ExactScalar::gaussian(
            num_rational::BigRational::new(1.into(), 2.into()),
            num_rational::BigRational::new(3.into(), 4.into()),
        )
    } else {
        ExactScalar::one(Field::Rational)
    };
    let domain = Basis::new("a".repeat(64), 2).unwrap();
    let codomain = Basis::new("b".repeat(64), 1).unwrap();
    let map = TypedMap::from_terms(
        domain,
        codomain,
        field,
        1,
        [
            MapTerm {
                key: TermKey {
                    row: 0,
                    col: 0,
                    monomial: Monomial::variable(0).unwrap(),
                },
                coefficient: first,
            },
            MapTerm {
                key: TermKey {
                    row: 0,
                    col: 1,
                    monomial: Monomial::variable(1).unwrap(),
                },
                coefficient: ExactScalar::one(field).negate(),
            },
        ],
    )
    .unwrap();
    let envelope = MapEnvelope::new(
        map,
        1,
        if gaussian {
            "gaussian_literal"
        } else {
            "literal_entries"
        },
    )
    .unwrap();
    let mut output = std::io::stdout().lock();
    if merged {
        let other = TypedMap::from_terms(
            Basis::new("a".repeat(64), 2).unwrap(),
            Basis::new("b".repeat(64), 1).unwrap(),
            Field::Rational,
            1,
            [
                MapTerm {
                    key: TermKey {
                        row: 0,
                        col: 0,
                        monomial: Monomial::variable(0).unwrap(),
                    },
                    coefficient: ExactScalar::rational(2.into(), 1.into()).unwrap(),
                },
                MapTerm {
                    key: TermKey {
                        row: 0,
                        col: 1,
                        monomial: Monomial::variable(1).unwrap(),
                    },
                    coefficient: ExactScalar::one(Field::Rational),
                },
            ],
        )
        .unwrap();
        let other = MapEnvelope::new(other, 1, "literal_entries").unwrap();
        let mut a = Vec::new();
        let mut b = Vec::new();
        offshell11::stream::write_map(&mut a, &envelope).unwrap();
        offshell11::stream::write_map(&mut b, &other).unwrap();
        let mut shards = [std::io::Cursor::new(a), std::io::Cursor::new(b)];
        offshell11::stream::merge_shards(&mut shards, &mut output).unwrap();
    } else {
        offshell11::stream::write_map(&mut output, &envelope).unwrap();
    }
}
