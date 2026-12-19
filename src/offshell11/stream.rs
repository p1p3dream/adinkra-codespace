//! Sequential exact-map wire format. Verification never materializes a map.
use crate::offshell11::polynomial::Monomial;
use crate::offshell11::scalar::{ExactScalar, Field};
use crate::offshell11::sparse_map::{Basis, Ideal, MapEnvelope, MapError, TermKey, TypedMap};
use sha2::{Digest, Sha256};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{self, Read, Seek, SeekFrom, Write};

const MAGIC: &[u8; 8] = b"OFF11MP1";
const MAX_COEFFICIENT_BYTES: usize = 4096;
const MAX_REFERENCE_READ_TERMS: u64 = 10_000;

#[derive(Debug)]
pub enum StreamError {
    Io(io::Error),
    Map(MapError),
    Invalid,
    ResourceLimit,
}
impl From<io::Error> for StreamError {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}
impl From<MapError> for StreamError {
    fn from(e: MapError) -> Self {
        Self::Map(e)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct StreamSummary {
    pub domain: Basis,
    pub codomain: Basis,
    pub field: Field,
    pub ideal: Ideal,
    pub parity: u8,
    pub degree_shift: i32,
    pub normalization_id: String,
    pub terms: u64,
    pub sha256: String,
}

fn emit<W: Write>(writer: &mut W, hasher: &mut Sha256, bytes: &[u8]) -> io::Result<()> {
    writer.write_all(bytes)?;
    hasher.update(bytes);
    Ok(())
}
fn take<R: Read>(reader: &mut R, hasher: &mut Sha256, buf: &mut [u8]) -> Result<(), StreamError> {
    reader.read_exact(buf)?;
    hasher.update(&*buf);
    Ok(())
}
fn read_u64<R: Read>(reader: &mut R, hasher: &mut Sha256) -> Result<u64, StreamError> {
    let mut buf = [0; 8];
    take(reader, hasher, &mut buf)?;
    Ok(u64::from_le_bytes(buf))
}
fn read_i32<R: Read>(reader: &mut R, hasher: &mut Sha256) -> Result<i32, StreamError> {
    let mut buf = [0; 4];
    take(reader, hasher, &mut buf)?;
    Ok(i32::from_le_bytes(buf))
}
fn read_u8<R: Read>(reader: &mut R, hasher: &mut Sha256) -> Result<u8, StreamError> {
    let mut buf = [0; 1];
    take(reader, hasher, &mut buf)?;
    Ok(buf[0])
}

struct Cursor<'a, R: Read> {
    reader: &'a mut R,
    hash: Sha256,
    summary: StreamSummary,
    remaining: u64,
    previous: Option<TermKey>,
}

impl<'a, R: Read> Cursor<'a, R> {
    fn open(reader: &'a mut R) -> Result<Self, StreamError> {
        let mut hash = Sha256::new();
        let mut magic = [0; 8];
        take(reader, &mut hash, &mut magic)?;
        if &magic != MAGIC {
            return Err(StreamError::Invalid);
        }
        let mut domain_hash = [0; 64];
        take(reader, &mut hash, &mut domain_hash)?;
        let mut codomain_hash = [0; 64];
        take(reader, &mut hash, &mut codomain_hash)?;
        let domain = Basis::new(
            std::str::from_utf8(&domain_hash).map_err(|_| StreamError::Invalid)?,
            read_u64(reader, &mut hash)?,
        )?;
        let codomain = Basis::new(
            std::str::from_utf8(&codomain_hash).map_err(|_| StreamError::Invalid)?,
            read_u64(reader, &mut hash)?,
        )?;
        let field = match read_u8(reader, &mut hash)? {
            0 => Field::Rational,
            1 => Field::Gaussian,
            _ => return Err(StreamError::Invalid),
        };
        let ideal = match read_u8(reader, &mut hash)? {
            0 => Ideal::None,
            1 => Ideal::NullConeUnreduced,
            _ => return Err(StreamError::Invalid),
        };
        let parity = read_u8(reader, &mut hash)?;
        if parity > 1 {
            return Err(StreamError::Invalid);
        }
        let degree_shift = read_i32(reader, &mut hash)?;
        let name_length = read_u8(reader, &mut hash)? as usize;
        if name_length == 0 || name_length > 128 {
            return Err(StreamError::Invalid);
        }
        let mut name = vec![0; name_length];
        take(reader, &mut hash, &mut name)?;
        let normalization_id = String::from_utf8(name).map_err(|_| StreamError::Invalid)?;
        if !normalization_id
            .bytes()
            .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
        {
            return Err(StreamError::Invalid);
        }
        let terms = read_u64(reader, &mut hash)?;
        Ok(Self {
            reader,
            hash,
            remaining: terms,
            previous: None,
            summary: StreamSummary {
                domain,
                codomain,
                field,
                ideal,
                parity,
                degree_shift,
                normalization_id,
                terms,
                sha256: String::new(),
            },
        })
    }

    fn next(&mut self) -> Result<Option<(TermKey, ExactScalar)>, StreamError> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let row = read_u64(self.reader, &mut self.hash)?;
        let col = read_u64(self.reader, &mut self.hash)?;
        if row >= self.summary.codomain.dimension || col >= self.summary.domain.dimension {
            return Err(StreamError::Invalid);
        }
        let mut exp = [0u16; 11];
        for e in &mut exp {
            let mut buf = [0; 2];
            take(self.reader, &mut self.hash, &mut buf)?;
            *e = u16::from_le_bytes(buf);
        }
        let key = TermKey {
            row,
            col,
            monomial: Monomial(exp),
        };
        if self.previous.as_ref().is_some_and(|prior| prior >= &key) {
            return Err(StreamError::Invalid);
        }
        self.previous = Some(key.clone());
        let mut length = [0; 2];
        take(self.reader, &mut self.hash, &mut length)?;
        let length = u16::from_le_bytes(length) as usize;
        if length == 0 || length > MAX_COEFFICIENT_BYTES {
            return Err(StreamError::Invalid);
        }
        let mut text = vec![0; length];
        take(self.reader, &mut self.hash, &mut text)?;
        let text = std::str::from_utf8(&text).map_err(|_| StreamError::Invalid)?;
        let coefficient =
            ExactScalar::from_canonical_text(text).map_err(|_| StreamError::Invalid)?;
        if coefficient.field() != self.summary.field || coefficient.is_zero() {
            return Err(StreamError::Invalid);
        }
        self.remaining -= 1;
        Ok(Some((key, coefficient)))
    }

    fn finish(mut self) -> Result<StreamSummary, StreamError> {
        if self.remaining != 0 {
            return Err(StreamError::Invalid);
        }
        let digest = self.hash.finalize();
        let mut expected = [0; 32];
        self.reader.read_exact(&mut expected)?;
        if digest[..] != expected {
            return Err(StreamError::Invalid);
        }
        let mut extra = [0; 1];
        if self.reader.read(&mut extra)? != 0 {
            return Err(StreamError::Invalid);
        }
        self.summary.sha256 = format!("{:x}", digest);
        Ok(self.summary)
    }
}

pub fn write_map<W: Write>(writer: &mut W, envelope: &MapEnvelope) -> io::Result<String> {
    let map = &envelope.map;
    let mut hash = Sha256::new();
    emit(writer, &mut hash, MAGIC)?;
    emit(writer, &mut hash, map.domain.hash.as_bytes())?;
    emit(writer, &mut hash, map.codomain.hash.as_bytes())?;
    emit(writer, &mut hash, &map.domain.dimension.to_le_bytes())?;
    emit(writer, &mut hash, &map.codomain.dimension.to_le_bytes())?;
    emit(
        writer,
        &mut hash,
        &[match map.field {
            Field::Rational => 0,
            Field::Gaussian => 1,
        }],
    )?;
    emit(
        writer,
        &mut hash,
        &[match map.ideal {
            Ideal::None => 0,
            Ideal::NullConeUnreduced => 1,
        }],
    )?;
    emit(writer, &mut hash, &[map.parity])?;
    emit(writer, &mut hash, &envelope.degree_shift.to_le_bytes())?;
    emit(writer, &mut hash, &[envelope.normalization_id.len() as u8])?;
    emit(writer, &mut hash, envelope.normalization_id.as_bytes())?;
    let count = map.terms().count() as u64;
    emit(writer, &mut hash, &count.to_le_bytes())?;
    for (key, coefficient) in map.terms() {
        emit(writer, &mut hash, &key.row.to_le_bytes())?;
        emit(writer, &mut hash, &key.col.to_le_bytes())?;
        for e in key.monomial.0 {
            emit(writer, &mut hash, &e.to_le_bytes())?;
        }
        let text = coefficient.canonical_text();
        if text.len() > MAX_COEFFICIENT_BYTES {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "coefficient too long",
            ));
        }
        emit(writer, &mut hash, &(text.len() as u16).to_le_bytes())?;
        emit(writer, &mut hash, text.as_bytes())?;
    }
    let digest = hash.finalize();
    writer.write_all(&digest)?;
    Ok(format!("{:x}", digest))
}

/// Write an already sorted exact term source without constructing a TypedMap.
/// The declared count is checked against the iterator. On any error the
/// destination may be partial, so callers must publish only after success.
pub fn write_sorted_terms<
    W: Write,
    I: IntoIterator<Item = Result<(TermKey, ExactScalar), StreamError>>,
>(
    writer: &mut W,
    header: &StreamSummary,
    terms: I,
) -> Result<StreamSummary, StreamError> {
    Basis::new(&header.domain.hash, header.domain.dimension)?;
    Basis::new(&header.codomain.hash, header.codomain.dimension)?;
    if header.parity > 1
        || !header.sha256.is_empty()
        || header.normalization_id.is_empty()
        || header.normalization_id.len() > 128
        || !header
            .normalization_id
            .bytes()
            .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
    {
        return Err(StreamError::Invalid);
    }
    let mut hash = Sha256::new();
    emit(writer, &mut hash, MAGIC)?;
    emit(writer, &mut hash, header.domain.hash.as_bytes())?;
    emit(writer, &mut hash, header.codomain.hash.as_bytes())?;
    emit(writer, &mut hash, &header.domain.dimension.to_le_bytes())?;
    emit(writer, &mut hash, &header.codomain.dimension.to_le_bytes())?;
    emit(
        writer,
        &mut hash,
        &[match header.field {
            Field::Rational => 0,
            Field::Gaussian => 1,
        }],
    )?;
    emit(
        writer,
        &mut hash,
        &[match header.ideal {
            Ideal::None => 0,
            Ideal::NullConeUnreduced => 1,
        }],
    )?;
    emit(writer, &mut hash, &[header.parity])?;
    emit(writer, &mut hash, &header.degree_shift.to_le_bytes())?;
    emit(writer, &mut hash, &[header.normalization_id.len() as u8])?;
    emit(writer, &mut hash, header.normalization_id.as_bytes())?;
    emit(writer, &mut hash, &header.terms.to_le_bytes())?;
    let mut previous: Option<TermKey> = None;
    let mut count = 0u64;
    for term in terms {
        let (key, coefficient) = term?;
        if count >= header.terms
            || key.row >= header.codomain.dimension
            || key.col >= header.domain.dimension
            || previous.as_ref().is_some_and(|prior| prior >= &key)
            || coefficient.field() != header.field
            || coefficient.is_zero()
        {
            return Err(StreamError::Invalid);
        }
        let text = coefficient.canonical_text();
        if text.len() > MAX_COEFFICIENT_BYTES {
            return Err(StreamError::ResourceLimit);
        }
        emit(writer, &mut hash, &key.row.to_le_bytes())?;
        emit(writer, &mut hash, &key.col.to_le_bytes())?;
        for exponent in key.monomial.0 {
            emit(writer, &mut hash, &exponent.to_le_bytes())?;
        }
        emit(writer, &mut hash, &(text.len() as u16).to_le_bytes())?;
        emit(writer, &mut hash, text.as_bytes())?;
        previous = Some(key);
        count += 1;
    }
    if count != header.terms {
        return Err(StreamError::Invalid);
    }
    let digest = hash.finalize();
    writer.write_all(&digest)?;
    let mut summary = header.clone();
    summary.sha256 = format!("{:x}", digest);
    Ok(summary)
}

pub fn verify_map<R: Read>(reader: &mut R) -> Result<StreamSummary, StreamError> {
    let mut cursor = Cursor::open(reader)?;
    while cursor.next()?.is_some() {}
    cursor.finish()
}

/// Construct only a bounded reference TypedMap after validating the entire
/// stream, including its digest. This is not the production large-map reader.
pub fn read_map_bounded<R: Read>(
    reader: &mut R,
    max_terms: u64,
) -> Result<(MapEnvelope, StreamSummary), StreamError> {
    if max_terms > MAX_REFERENCE_READ_TERMS {
        return Err(StreamError::ResourceLimit);
    }
    let mut cursor = Cursor::open(reader)?;
    if cursor.summary.terms > max_terms {
        return Err(StreamError::ResourceLimit);
    }
    let header = cursor.summary.clone();
    let mut map = TypedMap::zero_over(
        header.domain,
        header.codomain,
        header.field,
        header.ideal,
        header.parity,
    )?;
    while let Some((key, coefficient)) = cursor.next()? {
        map.insert(key, coefficient)?;
    }
    let summary = cursor.finish()?;
    let envelope = MapEnvelope::new(map, summary.degree_shift, &summary.normalization_id)?;
    Ok((envelope, summary))
}

/// Certify that declared column ranges cover the whole domain once and that
/// every term in each independently hashed shard lies in its declared range.
/// This certifies routing coverage, not that a producer emitted every term.
pub fn verify_column_partition<R: Read>(
    shards: &mut [R],
    ranges: &[(u64, u64)],
) -> Result<Vec<StreamSummary>, StreamError> {
    if shards.is_empty() || shards.len() > 1024 || shards.len() != ranges.len() {
        return Err(StreamError::ResourceLimit);
    }
    let mut summaries = Vec::with_capacity(shards.len());
    let mut next_column = 0u64;
    for (shard, &(start, end)) in shards.iter_mut().zip(ranges) {
        let mut cursor = Cursor::open(shard)?;
        let dimension = cursor.summary.domain.dimension;
        if start != next_column || end <= start || end > dimension {
            return Err(StreamError::Invalid);
        }
        if let Some(reference) = summaries.first() {
            let reference: &StreamSummary = reference;
            let current = &cursor.summary;
            if current.domain != reference.domain
                || current.codomain != reference.codomain
                || current.field != reference.field
                || current.ideal != reference.ideal
                || current.parity != reference.parity
                || current.degree_shift != reference.degree_shift
                || current.normalization_id != reference.normalization_id
            {
                return Err(StreamError::Invalid);
            }
        }
        while let Some((key, _)) = cursor.next()? {
            if key.col < start || key.col >= end {
                return Err(StreamError::Invalid);
            }
        }
        summaries.push(cursor.finish()?);
        next_column = end;
    }
    if next_column != summaries[0].domain.dimension {
        return Err(StreamError::Invalid);
    }
    Ok(summaries)
}

/// Compare a complete, disjoint column partition to an independently supplied
/// sorted term stream without constructing or writing the merged map. This is
/// a content certificate only when the expected iterator is derived from an
/// independent source formula or immutable reference, not from these shards.
pub fn verify_partition_content<R, I>(
    shards: &mut [R],
    ranges: &[(u64, u64)],
    expected: I,
) -> Result<(Vec<StreamSummary>, u64), StreamError>
where
    R: Read + Seek,
    I: IntoIterator<Item = Result<(TermKey, ExactScalar), StreamError>>,
{
    for shard in shards.iter_mut() {
        shard.seek(SeekFrom::Start(0))?;
    }
    let summaries = verify_column_partition(shards, ranges)?;
    let mut reference = expected.into_iter();
    let count = merge_pass(shards, &summaries, |actual| {
        let next = reference.next().ok_or(StreamError::Invalid)??;
        if actual != next {
            return Err(StreamError::Invalid);
        }
        Ok(())
    })?;
    if reference.next().transpose()?.is_some() {
        return Err(StreamError::Invalid);
    }
    Ok((summaries, count))
}

/// Merge sorted, exact shards with bounded per-shard state. Each input is
/// verified before use and checked again during both passes. Callers must
/// publish the output only after this function and a final verify_map succeed.
pub fn merge_shards<R: Read + Seek, W: Write>(
    shards: &mut [R],
    output: &mut W,
) -> Result<StreamSummary, StreamError> {
    if shards.is_empty() || shards.len() > 1024 {
        return Err(StreamError::ResourceLimit);
    }
    let mut trusted = Vec::with_capacity(shards.len());
    for shard in shards.iter_mut() {
        shard.seek(SeekFrom::Start(0))?;
        trusted.push(verify_map(shard)?);
    }
    let reference = trusted[0].clone();
    if trusted.iter().any(|s| {
        s.domain != reference.domain
            || s.codomain != reference.codomain
            || s.field != reference.field
            || s.ideal != reference.ideal
            || s.parity != reference.parity
            || s.degree_shift != reference.degree_shift
            || s.normalization_id != reference.normalization_id
    }) {
        return Err(StreamError::Invalid);
    }
    let count = merge_pass(shards, &trusted, |_| Ok(()))?;
    let mut hash = Sha256::new();
    let header = &reference;
    emit(output, &mut hash, MAGIC)?;
    emit(output, &mut hash, header.domain.hash.as_bytes())?;
    emit(output, &mut hash, header.codomain.hash.as_bytes())?;
    emit(output, &mut hash, &header.domain.dimension.to_le_bytes())?;
    emit(output, &mut hash, &header.codomain.dimension.to_le_bytes())?;
    emit(
        output,
        &mut hash,
        &[match header.field {
            Field::Rational => 0,
            Field::Gaussian => 1,
        }],
    )?;
    emit(
        output,
        &mut hash,
        &[match header.ideal {
            Ideal::None => 0,
            Ideal::NullConeUnreduced => 1,
        }],
    )?;
    emit(output, &mut hash, &[header.parity])?;
    emit(output, &mut hash, &header.degree_shift.to_le_bytes())?;
    emit(output, &mut hash, &[header.normalization_id.len() as u8])?;
    emit(output, &mut hash, header.normalization_id.as_bytes())?;
    emit(output, &mut hash, &count.to_le_bytes())?;
    let written = merge_pass(shards, &trusted, |(key, coefficient)| {
        emit(output, &mut hash, &key.row.to_le_bytes())?;
        emit(output, &mut hash, &key.col.to_le_bytes())?;
        for e in key.monomial.0 {
            emit(output, &mut hash, &e.to_le_bytes())?;
        }
        let text = coefficient.canonical_text();
        if text.len() > MAX_COEFFICIENT_BYTES {
            return Err(StreamError::ResourceLimit);
        }
        emit(output, &mut hash, &(text.len() as u16).to_le_bytes())?;
        emit(output, &mut hash, text.as_bytes())?;
        Ok(())
    })?;
    if written != count {
        return Err(StreamError::Invalid);
    }
    let digest = hash.finalize();
    output.write_all(&digest)?;
    let mut result = reference;
    result.terms = count;
    result.sha256 = format!("{:x}", digest);
    Ok(result)
}

fn merge_pass<R: Read + Seek>(
    shards: &mut [R],
    trusted: &[StreamSummary],
    mut emit_term: impl FnMut((TermKey, ExactScalar)) -> Result<(), StreamError>,
) -> Result<u64, StreamError> {
    for shard in shards.iter_mut() {
        shard.seek(SeekFrom::Start(0))?;
    }
    let mut cursors = shards
        .iter_mut()
        .map(Cursor::open)
        .collect::<Result<Vec<_>, _>>()?;
    let mut heads = cursors
        .iter_mut()
        .map(Cursor::next)
        .collect::<Result<Vec<_>, _>>()?;
    let mut heap = BinaryHeap::new();
    for (index, head) in heads.iter().enumerate() {
        if let Some((key, _)) = head {
            heap.push(Reverse((key.clone(), index)));
        }
    }
    let mut count = 0u64;
    while let Some(Reverse((key, _))) = heap.peek().cloned() {
        let mut coefficient = ExactScalar::zero(trusted[0].field);
        while heap.peek().is_some_and(|Reverse((next, _))| next == &key) {
            let Reverse((_, index)) = heap.pop().ok_or(StreamError::Invalid)?;
            let (_, value) = heads[index].take().ok_or(StreamError::Invalid)?;
            coefficient = coefficient.add(&value).map_err(|_| StreamError::Invalid)?;
            heads[index] = cursors[index].next()?;
            if let Some((next, _)) = &heads[index] {
                heap.push(Reverse((next.clone(), index)));
            }
        }
        if !coefficient.is_zero() {
            if coefficient.canonical_text().len() > MAX_COEFFICIENT_BYTES {
                return Err(StreamError::ResourceLimit);
            }
            emit_term((key, coefficient))?;
            count = count.checked_add(1).ok_or(StreamError::ResourceLimit)?;
        }
    }
    for (cursor, expected) in cursors.into_iter().zip(trusted.iter()) {
        if cursor.finish()? != *expected {
            return Err(StreamError::Invalid);
        }
    }
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::offshell11::sparse_map::{MapTerm, TypedMap};
    fn shard(terms: &[(u64, u8, i64)], normalization: &str) -> Vec<u8> {
        let domain = Basis::new("a".repeat(64), 3).unwrap();
        let codomain = Basis::new("b".repeat(64), 2).unwrap();
        let map = TypedMap::from_terms(
            domain,
            codomain,
            Field::Rational,
            1,
            terms.iter().map(|&(col, variable, value)| MapTerm {
                key: TermKey {
                    row: 0,
                    col,
                    monomial: Monomial::variable(variable as usize).unwrap(),
                },
                coefficient: ExactScalar::rational(value.into(), 1.into()).unwrap(),
            }),
        )
        .unwrap();
        let envelope = MapEnvelope::new(map, 1, normalization).unwrap();
        let mut bytes = Vec::new();
        write_map(&mut bytes, &envelope).unwrap();
        bytes
    }

    #[test]
    fn shard_merge_is_exact_and_bounded() {
        let a = shard(&[(0, 0, 1), (1, 1, 2)], "literal_entries");
        let b = shard(&[(0, 0, 3), (1, 1, -2)], "literal_entries");
        let c = shard(&[(2, 2, 5)], "literal_entries");
        let mut readers = [
            std::io::Cursor::new(a),
            std::io::Cursor::new(b),
            std::io::Cursor::new(c),
        ];
        let mut merged = Vec::new();
        let receipt = merge_shards(&mut readers, &mut merged).unwrap();
        let independently_verified = verify_map(&mut merged.as_slice()).unwrap();
        assert_eq!(receipt, independently_verified);
        assert_eq!(receipt.terms, 2);
        let expected = shard(&[(0, 0, 4), (2, 2, 5)], "literal_entries");
        assert_eq!(merged, expected);
        assert!(matches!(
            merge_shards::<std::io::Cursor<Vec<u8>>, Vec<u8>>(&mut [], &mut Vec::new()),
            Err(StreamError::ResourceLimit)
        ));
    }

    #[test]
    fn shard_merge_rejects_incompatible_and_corrupt_inputs() {
        let a = shard(&[(0, 0, 1)], "literal_entries");
        let b = shard(&[(1, 1, 1)], "different_entries");
        let mut incompatible = [std::io::Cursor::new(a.clone()), std::io::Cursor::new(b)];
        assert!(merge_shards(&mut incompatible, &mut Vec::new()).is_err());
        let mut corrupt = a.clone();
        *corrupt.last_mut().unwrap() ^= 1;
        let mut bad = [std::io::Cursor::new(a), std::io::Cursor::new(corrupt)];
        assert!(merge_shards(&mut bad, &mut Vec::new()).is_err());
    }
    #[test]
    fn heap_merge_many_identical_keys_is_exact() {
        let bytes = shard(&[(0, 0, 1)], "literal_entries");
        let mut readers = (0..1024)
            .map(|_| std::io::Cursor::new(bytes.clone()))
            .collect::<Vec<_>>();
        let mut output = Vec::new();
        let summary = merge_shards(&mut readers, &mut output).unwrap();
        assert_eq!(summary.terms, 1);
        assert_eq!(output, shard(&[(0, 0, 1024)], "literal_entries"));
    }
    #[test]
    fn sorted_writer_matches_existing_writer_without_map_materialization() {
        let expected = shard(&[(0, 0, 1), (1, 1, 2)], "literal_entries");
        let mut reader = expected.as_slice();
        let mut cursor = Cursor::open(&mut reader).unwrap();
        let mut terms = Vec::new();
        while let Some(term) = cursor.next().unwrap() {
            terms.push(term);
        }
        let mut header = cursor.finish().unwrap();
        header.sha256.clear();
        let mut actual = Vec::new();
        let result = write_sorted_terms(&mut actual, &header, terms.into_iter().map(Ok)).unwrap();
        assert_eq!(actual, expected);
        assert_eq!(result, verify_map(&mut actual.as_slice()).unwrap());
    }
    #[test]
    fn sorted_writer_rejects_wrong_order_count_basis_and_coefficients() {
        let expected = shard(&[(0, 0, 1), (1, 1, 2)], "literal_entries");
        let mut reader = expected.as_slice();
        let mut cursor = Cursor::open(&mut reader).unwrap();
        let a = cursor.next().unwrap().unwrap();
        let b = cursor.next().unwrap().unwrap();
        let mut header = cursor.finish().unwrap();
        header.sha256.clear();
        let bad = |h: &StreamSummary, t: Vec<(TermKey, ExactScalar)>| {
            write_sorted_terms(&mut Vec::new(), h, t.into_iter().map(Ok)).is_err()
        };
        assert!(bad(&header, vec![b.clone(), a.clone()]));
        assert!(bad(&header, vec![a.clone(), a.clone()]));
        assert!(bad(&header, vec![a.clone()]));
        let mut short = header.clone();
        short.terms = 1;
        assert!(bad(&short, vec![a.clone(), b.clone()]));
        let mut out_of_bounds = b.clone();
        out_of_bounds.0.col = header.domain.dimension;
        assert!(bad(&header, vec![a.clone(), out_of_bounds]));
        let mut wrong_field = b.clone();
        wrong_field.1 = ExactScalar::from_canonical_text("Qi:1/1,0/1").unwrap();
        assert!(bad(&header, vec![a.clone(), wrong_field]));
        let mut zero = b;
        zero.1 = ExactScalar::zero(Field::Rational);
        assert!(bad(&header, vec![a, zero]));
        let mut invalid_header = header;
        invalid_header.normalization_id = "Wrong".into();
        assert!(bad(&invalid_header, Vec::new()));
        let mut failed = Vec::new();
        assert!(write_sorted_terms(
            &mut failed,
            &short,
            std::iter::once(Err(StreamError::Invalid))
        )
        .is_err());
    }
    #[test]
    fn column_partition_checks_ranges_terms_and_digests() {
        let a = shard(&[(0, 0, 1), (1, 1, 2)], "literal_entries");
        let b = shard(&[(2, 2, 5)], "literal_entries");
        let mut good = [
            std::io::Cursor::new(a.clone()),
            std::io::Cursor::new(b.clone()),
        ];
        let receipts = verify_column_partition(&mut good, &[(0, 2), (2, 3)]).unwrap();
        assert_eq!(
            receipts.iter().map(|s| s.terms).collect::<Vec<_>>(),
            vec![2, 1]
        );
        let mut gap = [
            std::io::Cursor::new(a.clone()),
            std::io::Cursor::new(b.clone()),
        ];
        assert!(verify_column_partition(&mut gap, &[(0, 1), (2, 3)]).is_err());
        let mut overlap = [
            std::io::Cursor::new(a.clone()),
            std::io::Cursor::new(b.clone()),
        ];
        assert!(verify_column_partition(&mut overlap, &[(0, 2), (1, 3)]).is_err());
        let mut misplaced = [
            std::io::Cursor::new(a.clone()),
            std::io::Cursor::new(b.clone()),
        ];
        assert!(verify_column_partition(&mut misplaced, &[(0, 1), (1, 3)]).is_err());
        let mut tampered = b;
        *tampered.last_mut().unwrap() ^= 1;
        let mut corrupt = [std::io::Cursor::new(a), std::io::Cursor::new(tampered)];
        assert!(verify_column_partition(&mut corrupt, &[(0, 2), (2, 3)]).is_err());
    }

    #[test]
    fn partition_content_checks_complete_independent_expected_stream() {
        let a = shard(&[(0, 0, 1), (1, 1, 2)], "literal_entries");
        let b = shard(&[(2, 2, 5)], "literal_entries");
        let expected = vec![
            (
                TermKey {
                    row: 0,
                    col: 0,
                    monomial: Monomial::variable(0).unwrap(),
                },
                ExactScalar::rational(1.into(), 1.into()).unwrap(),
            ),
            (
                TermKey {
                    row: 0,
                    col: 1,
                    monomial: Monomial::variable(1).unwrap(),
                },
                ExactScalar::rational(2.into(), 1.into()).unwrap(),
            ),
            (
                TermKey {
                    row: 0,
                    col: 2,
                    monomial: Monomial::variable(2).unwrap(),
                },
                ExactScalar::rational(5.into(), 1.into()).unwrap(),
            ),
        ];
        let check = |left: Vec<u8>, right: Vec<u8>, terms: Vec<(TermKey, ExactScalar)>| {
            let mut readers = [std::io::Cursor::new(left), std::io::Cursor::new(right)];
            verify_partition_content(&mut readers, &[(0, 2), (2, 3)], terms.into_iter().map(Ok))
        };
        let (summaries, count) = check(a.clone(), b.clone(), expected.clone()).unwrap();
        assert_eq!(count, 3);
        assert_eq!(summaries.iter().map(|s| s.terms).sum::<u64>(), 3);
        assert!(check(a.clone(), b.clone(), expected[..2].to_vec()).is_err());
        let mut wrong = expected.clone();
        wrong[1].1 = ExactScalar::rational(3.into(), 1.into()).unwrap();
        assert!(check(a.clone(), b.clone(), wrong).is_err());
        let mut extra = expected.clone();
        extra.push(expected[2].clone());
        assert!(check(a.clone(), b.clone(), extra).is_err());
        let changed = shard(&[(2, 2, 6)], "literal_entries");
        assert!(check(a, changed, expected).is_err());
    }
    #[test]
    fn real_threeform_slice_roundtrips_through_column_shards() {
        let original =
            include_bytes!("../../docs/11d-offshell-work/P01/fb-p0-alpha0-threeform-div6.off11");
        let mut source = original.as_slice();
        let mut cursor = Cursor::open(&mut source).unwrap();
        let mut terms = Vec::new();
        while let Some(term) = cursor.next().unwrap() {
            terms.push(term);
        }
        let mut header = cursor.finish().unwrap();
        assert_eq!(terms.len(), 1320);
        assert_eq!(header.domain.dimension, 165);
        header.sha256.clear();
        let ranges = (0..15).map(|i| (11 * i, 11 * (i + 1))).collect::<Vec<_>>();
        let mut shards = Vec::new();
        for &(start, end) in &ranges {
            let selected = terms
                .iter()
                .filter(|(key, _)| start <= key.col && key.col < end)
                .cloned()
                .collect::<Vec<_>>();
            let mut shard_header = header.clone();
            shard_header.terms = selected.len() as u64;
            let mut bytes = Vec::new();
            write_sorted_terms(&mut bytes, &shard_header, selected.into_iter().map(Ok)).unwrap();
            shards.push(std::io::Cursor::new(bytes));
        }
        let summaries = verify_column_partition(&mut shards, &ranges).unwrap();
        assert_eq!(summaries.iter().map(|s| s.terms).sum::<u64>(), 1320);
        let mut joined = Vec::new();
        let receipt = merge_shards(&mut shards, &mut joined).unwrap();
        assert_eq!(joined, original);
        assert_eq!(receipt, verify_map(&mut joined.as_slice()).unwrap());
    }
    #[test]
    fn bounded_reader_roundtrips_real_slice_and_rejects_limits_or_corruption() {
        let source =
            include_bytes!("../../docs/11d-offshell-work/P01/fb-p0-alpha0-threeform-div6.off11");
        let (envelope, summary) = read_map_bounded(&mut source.as_slice(), 1320).unwrap();
        assert_eq!(summary.terms, 1320);
        assert_eq!(envelope.map.terms().count(), 1320);
        let mut output = Vec::new();
        assert_eq!(write_map(&mut output, &envelope).unwrap(), summary.sha256);
        assert_eq!(output, source);
        assert!(matches!(
            read_map_bounded(&mut source.as_slice(), 1319),
            Err(StreamError::ResourceLimit)
        ));
        assert!(matches!(
            read_map_bounded(&mut source.as_slice(), MAX_REFERENCE_READ_TERMS + 1),
            Err(StreamError::ResourceLimit)
        ));
        let mut corrupt = source.to_vec();
        *corrupt.last_mut().unwrap() ^= 1;
        assert!(read_map_bounded(&mut corrupt.as_slice(), 1320).is_err());
    }
    #[test]
    fn stream_roundtrip_and_corruption_controls() {
        let a = Basis::new("a".repeat(64), 2).unwrap();
        let b = Basis::new("b".repeat(64), 1).unwrap();
        let map = TypedMap::from_terms(
            a,
            b,
            Field::Rational,
            1,
            [
                MapTerm {
                    key: TermKey {
                        row: 0,
                        col: 0,
                        monomial: Monomial::variable(0).unwrap(),
                    },
                    coefficient: ExactScalar::one(Field::Rational),
                },
                MapTerm {
                    key: TermKey {
                        row: 0,
                        col: 1,
                        monomial: Monomial::variable(1).unwrap(),
                    },
                    coefficient: ExactScalar::one(Field::Rational).negate(),
                },
            ],
        )
        .unwrap();
        let envelope = MapEnvelope::new(map, 1, "literal_entries").unwrap();
        let mut bytes = Vec::new();
        let digest = write_map(&mut bytes, &envelope).unwrap();
        let summary = verify_map(&mut bytes.as_slice()).unwrap();
        assert_eq!(summary.terms, 2);
        assert_eq!(summary.sha256, digest);
        assert_eq!(summary.degree_shift, 1);
        let mut bad_parity = bytes.clone();
        bad_parity[154] = 2;
        let body = bad_parity.len() - 32;
        let corrected = Sha256::digest(&bad_parity[..body]);
        bad_parity[body..].copy_from_slice(&corrected);
        assert!(verify_map(&mut bad_parity.as_slice()).is_err());
        let mut bad_row = bytes.clone();
        let first_term = 8 + 64 + 64 + 8 + 8 + 1 + 1 + 1 + 4 + 1 + "literal_entries".len() + 8;
        bad_row[first_term] = 1; // Codomain has one row, so row 1 is invalid.
        let body = bad_row.len() - 32;
        let corrected = Sha256::digest(&bad_row[..body]);
        bad_row[body..].copy_from_slice(&corrected);
        assert!(verify_map(&mut bad_row.as_slice()).is_err());
        let last = bytes.len() - 1;
        bytes[last] ^= 1;
        assert!(verify_map(&mut bytes.as_slice()).is_err());
        bytes.pop();
        assert!(verify_map(&mut bytes.as_slice()).is_err());
    }
}
