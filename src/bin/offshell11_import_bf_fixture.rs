#[path = "../offshell11/mod.rs"]
mod offshell11;

use offshell11::polynomial::Monomial;
use offshell11::scalar::{ExactScalar, Field};
use offshell11::sparse_map::{Basis, Ideal, TermKey};
use offshell11::stream::{StreamError, StreamSummary};
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

const EXPECTED_BYTES: u64 = 124_895_264;
const EXPECTED_SHA256: &str = "df9708491406e7dc6a6ba8849b1f0903a69002b7b30b7bc241bedaaae72f6600";
const BF_OFFSET: u64 = 32;
const SIX_FB_OFFSET: u64 = 10_407_968;
const METRIC_ROWS: usize = 66;
const THREEFORM_ROWS: usize = 165;
const FERMION_COLUMNS: usize = 352;
const BOSON_COLUMNS: usize = 231;

#[derive(Clone, Copy)]
enum Slice {
    BfMetric,
    FbMetric,
    BfThreeform,
    FbThreeform,
}
impl Slice {
    fn is_fb(self) -> bool {
        matches!(self, Self::FbMetric | Self::FbThreeform)
    }
    fn is_threeform(self) -> bool {
        matches!(self, Self::BfThreeform | Self::FbThreeform)
    }
    fn accepts_column(self, col: usize) -> bool {
        match self {
            Self::BfMetric | Self::BfThreeform => true,
            Self::FbMetric => col < METRIC_ROWS,
            Self::FbThreeform => col >= METRIC_ROWS,
        }
    }
    fn normalization_id(self) -> &'static str {
        match self {
            Self::BfMetric => "internal_bf_alpha0_metric_slice_v1",
            Self::FbMetric => "internal_fb_p0_alpha0_metric_div6_v1",
            Self::BfThreeform => "internal_bf_alpha0_threeform_slice_v1",
            Self::FbThreeform => "internal_fb_p0_alpha0_threeform_div6_v1",
        }
    }
}

fn basis_hash(prefix: &str, labels: &[String]) -> String {
    let mut hash = Sha256::new();
    hash.update(prefix.as_bytes());
    hash.update(b"\n");
    for label in labels {
        hash.update(label.as_bytes());
        hash.update(b"\n");
    }
    format!("{:x}", hash.finalize())
}

fn boxed<E: std::fmt::Debug>(error: E) -> Box<dyn std::error::Error> {
    format!("{error:?}").into()
}

fn run(path: &str, slice: Slice) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = File::open(path)?;
    let before = file.metadata()?;
    if before.len() != EXPECTED_BYTES {
        return Err("legacy payload length mismatch".into());
    }
    let mut digest = Sha256::new();
    std::io::copy(&mut file, &mut digest)?;
    if format!("{:x}", digest.finalize()) != EXPECTED_SHA256 {
        return Err("legacy payload digest mismatch".into());
    }
    file.seek(SeekFrom::Start(0))?;
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic)?;
    if &magic != b"QGAUGEP1" {
        return Err("legacy payload magic mismatch".into());
    }
    let mut metric_labels = Vec::with_capacity(METRIC_ROWS);
    for a in 0..11 {
        for b in a..11 {
            metric_labels.push(format!("h_{a}_{b}"));
        }
    }
    let mut fermion_labels = Vec::with_capacity(FERMION_COLUMNS);
    for a in 0..11 {
        for spin in 0..32 {
            fermion_labels.push(format!("psi_{a}_{spin}"));
        }
    }
    let mut threeform_labels = Vec::with_capacity(THREEFORM_ROWS);
    for a in 0..11 {
        for b in (a + 1)..11 {
            for c in (b + 1)..11 {
                threeform_labels.push(format!("A_{a}_{b}_{c}"));
            }
        }
    }
    let boson_basis = if slice.is_threeform() {
        Basis::new(
            basis_hash("offshell11:threeform:v1", &threeform_labels),
            THREEFORM_ROWS as u64,
        )
        .map_err(boxed)?
    } else {
        Basis::new(basis_hash("offshell11:metric:v1", &metric_labels), 66).map_err(boxed)?
    };
    let fermion_basis =
        Basis::new(basis_hash("offshell11:fermion:v1", &fermion_labels), 352).map_err(boxed)?;
    let (domain, codomain) = if slice.is_fb() {
        (boson_basis, fermion_basis)
    } else {
        (fermion_basis, boson_basis)
    };
    let offset = match slice {
        Slice::BfMetric => BF_OFFSET,
        Slice::BfThreeform => BF_OFFSET + (METRIC_ROWS * FERMION_COLUMNS * 4) as u64,
        Slice::FbMetric | Slice::FbThreeform => SIX_FB_OFFSET,
    };
    file.seek(SeekFrom::Start(offset))?;
    let mut coefficient = [0u8; 4];
    let rows = if slice.is_fb() {
        FERMION_COLUMNS
    } else if slice.is_threeform() {
        THREEFORM_ROWS
    } else {
        METRIC_ROWS
    };
    let cols = if slice.is_fb() {
        BOSON_COLUMNS
    } else {
        FERMION_COLUMNS
    };
    let mut term_count = 0u64;
    for _row in 0..rows {
        for col in 0..cols {
            file.read_exact(&mut coefficient)?;
            let value = i32::from_le_bytes(coefficient);
            if value != 0 && slice.accepts_column(col) {
                term_count += 1;
            }
        }
    }
    let after = file.metadata()?;
    if before.len() != after.len() || before.modified()? != after.modified()? {
        return Err("legacy payload changed during import".into());
    }
    let header = StreamSummary {
        domain,
        codomain,
        field: Field::Rational,
        ideal: Ideal::None,
        parity: 1,
        degree_shift: if slice.is_fb() { 1 } else { 0 },
        normalization_id: slice.normalization_id().into(),
        terms: term_count,
        sha256: String::new(),
    };
    file.seek(SeekFrom::Start(offset))?;
    let mut row = 0usize;
    let mut col = 0usize;
    let source_terms = std::iter::from_fn(|| {
        while row < rows {
            let current_row = row;
            let current_col = col;
            col += 1;
            if col == cols {
                col = 0;
                row += 1;
            }
            let mut bytes = [0u8; 4];
            if let Err(error) = file.read_exact(&mut bytes) {
                return Some(Err(StreamError::Io(error)));
            }
            let value = i32::from_le_bytes(bytes);
            if value != 0 && slice.accepts_column(current_col) {
                let coefficient = match ExactScalar::rational(
                    value.into(),
                    (if slice.is_fb() { 6 } else { 1 }).into(),
                ) {
                    Ok(value) => value,
                    Err(error) => return Some(Err(StreamError::Map(error.into()))),
                };
                return Some(Ok((
                    TermKey {
                        row: current_row as u64,
                        col: if slice.is_fb() && slice.is_threeform() {
                            (current_col - METRIC_ROWS) as u64
                        } else {
                            current_col as u64
                        },
                        monomial: Monomial(if slice.is_fb() {
                            [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
                        } else {
                            [0; 11]
                        }),
                    },
                    coefficient,
                )));
            }
        }
        None
    });
    let stdout = std::io::stdout();
    let mut output = stdout.lock();
    offshell11::stream::write_sorted_terms(&mut output, &header, source_terms).map_err(boxed)?;
    let after = file.metadata()?;
    if before.len() != after.len() || before.modified()? != after.modified()? {
        return Err("legacy payload changed during streaming import".into());
    }
    file.seek(SeekFrom::Start(0))?;
    let mut final_digest = Sha256::new();
    std::io::copy(&mut file, &mut final_digest)?;
    if format!("{:x}", final_digest.finalize()) != EXPECTED_SHA256 {
        return Err("legacy payload digest changed during streaming import".into());
    }
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 2 {
        eprintln!("usage: offshell11_import_bf_fixture MODE PAYLOAD");
        std::process::exit(2);
    }
    let slice = match args[0].as_str() {
        "--import-qgauge-bf-metric-alpha0" => Slice::BfMetric,
        "--import-qgauge-six-fb-metric-p0-alpha0" => Slice::FbMetric,
        "--import-qgauge-bf-threeform-alpha0" => Slice::BfThreeform,
        "--import-qgauge-six-fb-threeform-p0-alpha0" => Slice::FbThreeform,
        _ => {
            eprintln!("unknown bounded import mode: {}", args[0]);
            std::process::exit(2);
        }
    };
    if let Err(error) = run(&args[1], slice) {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
