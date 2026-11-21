//! Streaming bridge from the certified PBW source to the complete cubic plan.
//! A finished word range is an additive shard, not a prepotential certificate.

use std::ffi::{CStr, c_char, c_void};
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::ptr::NonNull;
use std::time::Instant;
use std::collections::BTreeSet;

use sha2::{Digest, Sha256};

use super::cuda_backend::{PersistentGroupLaneAdapter, ResidentTerminalView};
use super::p3_weyl_hook_response::{
    CUBIC_HOOK_SKETCH_ROWS, CUBIC_MONOMIAL_COUNT, CUBIC_PLAN_PAIRS, CubicPlanEntry, CubicSketchPlan,
    build_primal_cubic_sketch_plan, cubic_ordinal,
};
use super::p4_weyl_hook_response::{
    QUARTIC_HOOK_SKETCH_ROWS, QUARTIC_INTEGER_DENOMINATOR, build_primal_quartic_sketch_plan,
};
use super::{
    FUNCTIONAL_ROW_COUNT, GPU_FX_PRIMES, GPU_FX_SCHEMA, GaussianResidue, ModularFxStaticData,
    i128_mod,
};
use crate::second_momentum_gpu_group::{
    ExactUnionBatch, GpuFxTranche, GroupRuntimeIdentity, GroupWordOrchestrationConfig,
    orchestrate_group_words_with_batch_observer, prepare_cuda_column_group,
    prepare_full_cuda_column_group, restrict_prepared_group, source_group_identity_sha256,
};
use crate::second_momentum_gpu_jobs::GroupExecutionConfig;
use crate::second_momentum_p3_gpu_production::{P3ProductionJobKey, parse_group_list};

#[path = "p2_weyl_hook_plan.rs"]
mod p2_weyl_hook_plan;
use p2_weyl_hook_plan::build_quadratic_plan;

const GIB: u64 = 1 << 30;

#[path = "p3_p0_capture.rs"]
mod p0_capture;

#[repr(C)]
struct ResidentMomentum {
    pair: u32,
    weights: [u32; 3],
}
const _: () = assert!(std::mem::size_of::<ResidentMomentum>() == 16);

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Symbol {
    Leading,
    Cubic,
    Quartic,
}

impl Symbol {
    fn name(self) -> &'static str {
        match self {
            Self::Leading => "leading",
            Self::Cubic => "cubic",
            Self::Quartic => "quartic",
        }
    }
    fn schema(self, physical_x5: bool) -> &'static str {
        match (self, physical_x5) {
            (Self::Leading, false) => "11d-primal-weyl-leading-pbw-sketch-shard-v1",
            (Self::Cubic, false) => "11d-primal-weyl-cubic-pbw-sketch-shard-v1",
            (Self::Leading, true) => "11d-primal-physical-x5-highest-leading-pbw-sketch-shard-v1",
            (Self::Cubic, true) => "11d-primal-physical-x5-highest-cubic-pbw-sketch-shard-v1",
            (Self::Quartic, _) => "11d-primal-physical-x5-highest-quartic-pbw-sketch-shard-v1",
        }
    }
    pub(super) fn rows(self) -> usize {
        match self {
            Self::Leading => FUNCTIONAL_ROW_COUNT,
            Self::Cubic => CUBIC_HOOK_SKETCH_ROWS,
            Self::Quartic => QUARTIC_HOOK_SKETCH_ROWS,
        }
    }
    pub(super) fn build(self, data: &ModularFxStaticData) -> Result<CubicSketchPlan, String> {
        match self {
            Self::Leading => build_quadratic_plan(data),
            Self::Cubic => build_primal_cubic_sketch_plan(data),
            Self::Quartic => build_primal_quartic_sketch_plan(data),
        }
    }
}

#[derive(Clone,Copy,PartialEq)]
enum Profile { Cartesian, TransverseHigh, TransverseLow, ScalarFormsLow }

impl Profile {
    fn route(self) -> i32 {
        match self { Self::TransverseHigh=>1, Self::TransverseLow=>2, _=>0 }
    }
    fn name(self) -> &'static str {
        match self {
            Self::Cartesian => "first-cartesian-axis",
            Self::TransverseHigh => "highest-transverse-Koszul",
            Self::TransverseLow => "lowest-transverse-Koszul",
            Self::ScalarFormsLow => "lowest-scalar-forms",
        }
    }
    fn schema(self, symbol: Symbol, physical: bool) -> String {
        match self {
            Self::Cartesian => symbol.schema(physical).to_owned(),
            Self::TransverseHigh => format!("11d-primal-physical-x5-highest-transverse-{}-shard-v1",symbol.name()),
            Self::TransverseLow => format!("11d-primal-physical-x5-lowest-transverse-{}-shard-v1",symbol.name()),
            Self::ScalarFormsLow => format!("11d-primal-physical-x5-lowest-scalar-forms-{}-shard-v1",symbol.name()),
        }
    }
    fn rows(self, symbol: Symbol) -> usize {
        if self.route()==0 { return symbol.rows(); }
        match symbol {
            Symbol::Leading=>286*64,Symbol::Cubic=>1001*64,Symbol::Quartic=>3003*32,
        }
    }
}

unsafe extern "C" {
    fn fk_cubic_stream_open(
        device: i32,
        leading: i32,
        width: u32,
        capacity: u32,
        cap: u64,
        offsets: *const u32,
        entries: *const CubicPlanEntry,
        count: u32,
        handle: *mut *mut c_void,
        err: *mut c_char,
        len: usize,
    ) -> i32;
    fn fk_cubic_stream_push(
        handle: *mut c_void,
        keys: *const u64,
        coeff: *const u32,
        count: u32,
        ms: *mut f32,
        err: *mut c_char,
        len: usize,
    ) -> i32;
    fn fk_cubic_stream_read(
        handle: *mut c_void,
        out: *mut GaussianResidue,
        err: *mut c_char,
        len: usize,
    ) -> i32;
    fn fk_cubic_stream_allocated_bytes(handle: *const c_void) -> u64;
    fn fk_cubic_stream_restore_leading(
        handle: *mut c_void,
        rows: *const GaussianResidue,
        count: usize,
        err: *mut c_char,
        len: usize,
    ) -> i32;
    fn fk_hook_stream_push_resident(
        handle: *mut c_void,
        source: *const c_void,
        count: u32,
        source_device: i32,
        lane: u32,
        momentum: *const ResidentMomentum,
        momentum_count: u32,
        ms: *mut f32,
        err: *mut c_char,
        len: usize,
    ) -> i32;
    fn fk_cubic_stream_close(handle: *mut c_void);
}

pub(super) struct CudaStream {
    handle: NonNull<c_void>,
    width: usize,
    max_keys: usize,
    symbol: Symbol,
}

fn check(status: i32, error: &[c_char; 512]) -> Result<(), String> {
    if status == 0 {
        return Ok(());
    }
    let text = unsafe { CStr::from_ptr(error.as_ptr()) }.to_string_lossy();
    Err(format!("CUDA cubic stream: {text}"))
}

impl CudaStream {
    pub(super) fn new(
        plan: &CubicSketchPlan,
        symbol: Symbol,
        device: i32,
        width: usize,
        max_keys: usize,
        cap: u64,
    ) -> Result<Self, String> {
        Self::new_mode(plan,symbol,device,width,max_keys,cap,Profile::Cartesian)
    }

    fn new_mode(
        plan: &CubicSketchPlan,
        symbol: Symbol,
        device: i32,
        width: usize,
        max_keys: usize,
        cap: u64,
        profile: Profile,
    ) -> Result<Self, String> {
        let mode = profile.route() * 4 + match symbol {
            Symbol::Leading => 1,
            Symbol::Cubic => 0,
            Symbol::Quartic => 2,
        };
        Self::open_bound(plan, symbol, device, width, max_keys, cap, mode)
    }

    fn open_bound(
        plan: &CubicSketchPlan, symbol: Symbol, device: i32, width: usize,
        max_keys: usize, cap: u64, mode: i32,
    ) -> Result<Self, String> {
        if !(1..=3).contains(&width) || plan.offsets.len() != 6 * 32 * CUBIC_PLAN_PAIRS + 1 {
            return Err("invalid cubic plan or lane width".into());
        }
        let mut handle = std::ptr::null_mut();
        let mut error = [0; 512];
        let status = unsafe {
            fk_cubic_stream_open(
                device,
                mode,
                width as u32,
                u32::try_from(max_keys).map_err(|_| "too many source keys")?,
                cap,
                plan.offsets.as_ptr(),
                plan.entries.as_ptr(),
                u32::try_from(plan.entries.len()).map_err(|_| "too many plan entries")?,
                &mut handle,
                error.as_mut_ptr(),
                error.len(),
            )
        };
        check(status, &error)?;
        Ok(Self {
            handle: NonNull::new(handle).ok_or("CUDA returned a null stream")?,
            width,
            max_keys,
            symbol,
        })
    }

    fn prepare(
        &self,
        batch: &ExactUnionBatch,
        coefficients: &mut Vec<u32>,
        input_scale: u32,
    ) -> Result<(), String> {
        if batch.keys.len() > self.max_keys
            || batch.telemetry.active_columns != self.width
            || batch.key_major_values.len() != batch.keys.len() * self.width
        {
            return Err("cubic source union shape changed".into());
        }
        coefficients.clear();
        coefficients.reserve(batch.key_major_values.len() * 3);
        for lane_values in batch.key_major_values.chunks_exact(self.width) {
            for prime in GPU_FX_PRIMES {
                coefficients.extend(lane_values.iter().map(|&v| {
                    let residue = i128_mod(v, prime);
                    if input_scale == 1 {
                        residue
                    } else {
                        (u64::from(residue) * u64::from(input_scale) % u64::from(prime)) as u32
                    }
                }));
            }
        }
        Ok(())
    }

    pub(super) fn push(&mut self, keys: &[u64], coefficients: &[u32]) -> Result<f32, String> {
        if keys.len() > self.max_keys || coefficients.len() != keys.len() * 3 * self.width {
            return Err("invalid prepared hook source union".into());
        }
        if keys.is_empty() {
            return Ok(0.0);
        }
        let mut milliseconds = 0.0;
        let mut error = [0; 512];
        let status = unsafe {
            fk_cubic_stream_push(
                self.handle.as_ptr(),
                keys.as_ptr(),
                coefficients.as_ptr(),
                keys.len() as u32,
                &mut milliseconds,
                error.as_mut_ptr(),
                error.len(),
            )
        };
        check(status, &error)?;
        Ok(milliseconds)
    }

    fn push_resident(
        &mut self,
        lane: usize,
        view: &ResidentTerminalView<'_>,
        momentum: &[([usize; 2], i64)],
        scale: u32,
    ) -> Result<f32, String> {
        if lane >= self.width || !(1..=66).contains(&momentum.len()) {
            return Err("resident source requires a valid lane and 1..=66 momentum weights".into());
        }
        let inverses = if self.symbol == Symbol::Quartic {
            GPU_FX_PRIMES.map(|p| super::inverse_mod(QUARTIC_INTEGER_DENOMINATOR, p))
        } else {
            [338460347, 863347465, 202964348]
        };
        let terms: Vec<_> = momentum
            .iter()
            .map(|&(pair, v)| ResidentMomentum {
                pair: pair[0] as u32 | ((pair[1] as u32) << 4),
                // i128 covers the product of the signed i64 reciprocal weight
                // and the two small normalizations before reducing.
                weights: std::array::from_fn(|slot| {
                    i128_mod(
                        i128::from(v) * i128::from(scale) * i128::from(inverses[slot]),
                        GPU_FX_PRIMES[slot],
                    )
                }),
            })
            .collect();
        let mut ms = 0.0;
        let mut error = [0; 512];
        // Native consumption synchronizes its stream even on CUDA failures.
        // The adapter retains ownership of the immutable view for this call.
        let status = unsafe {
            fk_hook_stream_push_resident(
                self.handle.as_ptr(),
                view.entries,
                view.count,
                view.device,
                lane as u32,
                terms.as_ptr(),
                terms.len() as u32,
                &mut ms,
                error.as_mut_ptr(),
                error.len(),
            )
        };
        check(status, &error)?;
        Ok(ms)
    }

    pub(super) fn read(&self) -> Result<Vec<GaussianResidue>, String> {
        let mut rows = vec![GaussianResidue::zero(); 3 * self.width * self.symbol.rows()];
        let mut error = [0; 512];
        let status = unsafe {
            fk_cubic_stream_read(
                self.handle.as_ptr(),
                rows.as_mut_ptr(),
                error.as_mut_ptr(),
                error.len(),
            )
        };
        check(status, &error)?;
        for (slot, chunk) in rows
            .chunks_exact(self.width * self.symbol.rows())
            .enumerate()
        {
            let p = GPU_FX_PRIMES[slot];
            if chunk.iter().any(|v| v.real >= p || v.imaginary >= p) {
                return Err("out-of-field cubic device result".into());
            }
        }
        Ok(rows)
    }
}

impl Drop for CudaStream {
    fn drop(&mut self) {
        unsafe { fk_cubic_stream_close(self.handle.as_ptr()) };
    }
}

pub(crate) fn build_canonical_compact_leading_plan(
    data: &[ModularFxStaticData; 3],
) -> Result<CubicSketchPlan, String> {
    let plan = build_quadratic_plan(&data[0])?;
    if plan_sha(Symbol::Leading, &plan)
        != "dbf9090328db81486dd3f2c158591f97fba3673bb44bdbc12c09c72ee24dff6e"
    {
        return Err("canonical compact leading plan changed".into());
    }
    for other in &data[1..] {
        if build_quadratic_plan(other)? != plan {
            return Err("canonical compact leading integer lift differs by prime".into());
        }
    }
    Ok(plan)
}

pub(crate) struct CanonicalCompactLeading {
    stream: CudaStream,
    fallback_coefficients: Vec<u32>,
}

impl CanonicalCompactLeading {
    pub(crate) fn new(
        plan: &CubicSketchPlan, device: i32, width: usize, max_keys: usize, cap: u64,
    ) -> Result<Self, String> {
        let stream = CudaStream::open_bound(plan, Symbol::Leading, device, width, max_keys, cap, 3)?;
        Ok(Self { stream, fallback_coefficients: Vec::new() })
    }

    pub(crate) fn resident_bytes(&self) -> u64 {
        unsafe { fk_cubic_stream_allocated_bytes(self.stream.handle.as_ptr()) }
    }

    pub(crate) fn restore(&mut self, columns: &[&[Vec<GaussianResidue>]]) -> Result<(), String> {
        if columns.len() != 3 || columns.iter().any(|field| {
            field.len() != self.stream.width || field.iter().any(|lane| lane.len() != FUNCTIONAL_ROW_COUNT)
        }) {
            return Err("canonical compact leading saved row shape changed".into());
        }
        let rows = columns.iter().flat_map(|field| field.iter().flatten().copied())
            .collect::<Vec<_>>();
        let mut error = [0; 512];
        let status = unsafe {
            fk_cubic_stream_restore_leading(
                self.stream.handle.as_ptr(), rows.as_ptr(), rows.len(),
                error.as_mut_ptr(), error.len(),
            )
        };
        check(status, &error)
    }

    pub(crate) fn push(
        &mut self, batch: &ExactUnionBatch, shared_coefficients: Option<&[u32]>,
    ) -> Result<f32, String> {
        let coefficients = match shared_coefficients {
            Some(values) => values,
            None => {
                self.stream.prepare(batch, &mut self.fallback_coefficients, 1)?;
                &self.fallback_coefficients
            }
        };
        self.stream.push(&batch.keys, coefficients)
    }

    pub(crate) fn read(&self) -> Result<Vec<GaussianResidue>, String> {
        self.stream.read()
    }
}

fn plan_sha(symbol: Symbol, plan: &CubicSketchPlan) -> String {
    let mut hash = Sha256::new();
    hash.update(format!(
        "11d-weyl-{}-common-integer-plan-v1\0",
        symbol.name()
    ));
    for offset in &plan.offsets {
        hash.update(offset.to_le_bytes());
    }
    for e in &plan.entries {
        hash.update(e.real.to_le_bytes());
        hash.update(e.imaginary.to_le_bytes());
        hash.update(e.coordinate.to_le_bytes());
        hash.update([e.axis, e.sector]);
    }
    format!("{:x}", hash.finalize())
}

fn atomic_new(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>,
) -> Result<(), String> {
    let tmp = path.with_extension(format!("tmp.{}", std::process::id()));
    let f = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&tmp)
        .map_err(|e| e.to_string())?;
    let mut f = BufWriter::new(f);
    let result = write(&mut f)
        .and_then(|()| f.flush())
        .and_then(|()| f.get_ref().sync_all())
        .and_then(|()| fs::hard_link(&tmp, path))
        .and_then(|()| File::open(path.parent().unwrap())?.sync_all());
    let _ = fs::remove_file(tmp);
    result.map_err(|e| format!("publish {}: {e}", path.display()))
}

type ReciprocalWeights = Vec<Vec<([usize; 2], i64)>>;

fn canonical_reciprocal_words(c: usize, maps: &Path) -> Result<(String, ReciprocalWeights), String> {
    match c {
        0..=52 => crate::eleven_dimensional_second_momentum_full_fx::canonical_resident_reciprocal_words(c, maps),
        53..=61 => crate::eleven_dimensional_second_momentum_20001_fx::canonical_resident_reciprocal_words(c - 53),
        62..=76 => crate::eleven_dimensional_second_momentum_30001_fx::canonical_resident_reciprocal_words(c - 62),
        _ => return Err("canonical reciprocal source ordinal is outside 0..77".into()),
    }.map_err(|e| e.to_string())
}

fn canonical_word_has_pair(word: &[([usize; 2], i64)], pairs: &[usize]) -> Result<bool, String> {
    if word.is_empty() {
        return Err("empty reciprocal word".into());
    }
    let mut active = false;
    for &([a, b], value) in word {
        if a > b || b >= 11 || value == 0 {
            return Err("invalid canonical reciprocal word".into());
        }
        active |= pairs.binary_search(&(a * (23 - a) / 2 + b - a)).is_ok();
    }
    Ok(active)
}

fn cubic_projection_source_pairs(triples: &[usize]) -> Vec<usize> {
    let mut pairs = Vec::new();
    for a in 0_u8..11 {
        for b in a..11 {
            if (0_u8..11).any(|c| triples.binary_search(&cubic_ordinal([a,b,c]).unwrap()).is_ok()) {
                let (a,b) = (usize::from(a),usize::from(b));
                pairs.push(a*(23-a)/2+b-a);
            }
        }
    }
    pairs
}

fn canonical_reciprocal_support(
    groups: &[usize], maps: &Path, out: &Path, pairs: &[usize],
) -> Result<(), String> {
    fs::create_dir_all(out).map_err(|e|e.to_string())?;
    for &group in groups {
        let ords=P3ProductionJobKey::new(group,0)?.global_ordinals()?;
        let mut lanes=Vec::new();
        for &c in &ords {
            let (digest,weights)=canonical_reciprocal_words(c,maps)?;
            let mut kept=Vec::new();
            let mut counts=[0_usize;66];
            for (word,w) in weights.iter().enumerate() {
                let attended=canonical_word_has_pair(w,pairs)?;
                for &([a,b], _) in w {
                    let slot=a*(23-a)/2+b-a;
                    counts[slot]+=1;
                }
                if attended {kept.push(word);}
            }
            let words=weights.len();
            lanes.push(serde_json::json!({"ordinal":c,"reciprocal_map_sha256":digest,
                "word_count":words,"retained_word_ordinals":kept,
                "pair_entry_counts":counts.to_vec(),"reciprocal_words":weights}));
        }
        let report=serde_json::json!({"schema":"11d-canonical-reciprocal-pair-support-v1",
            "group":group,"ordinals":ords,"pairs":pairs,"lanes":lanes,"contraction_executed":false});
        atomic_new(&out.join(format!("pair-support-g{group:02}.json")),|f|{
            serde_json::to_writer(f,&report).map_err(std::io::Error::other)
        })?;
    }
    Ok(())
}

// CLI words are half-open. Each artifact covers exactly that range, or all
// words when the range is omitted. Multiple selected groups share one plan.
pub(crate) fn command(args: &[String]) -> Result<(), String> {
    if args.get(1).is_some_and(|x| x=="adynkra-11d-second-momentum-p3-gpu-p0-capture") {
        return p0_capture::command(args);
    }
    if !(5..=8).contains(&args.len()) {
        return Err("usage: ...-gpu-{cubic,leading,joint,physical-x5,physical-x5-leading,physical-x5-quartic,physical-x5-all-weyl}-stream GROUPS MAPS OUT [all|START:END] [DEVICE] [DEVICE_CAP_BYTES]".into());
    }
    let physical_x5 = matches!(
        args[1].as_str(),
        "adynkra-11d-second-momentum-p3-gpu-physical-x5-stream"
            | "adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream"
            | "adynkra-11d-second-momentum-p3-gpu-physical-x5-quartic-stream"
            | "adynkra-11d-second-momentum-p3-gpu-physical-x5-all-weyl-stream"
    );
    let transverse = match std::env::var("ADYNKRA_FK_X5_TRANSVERSE_VECTOR").ok().as_deref() {
        None|Some("0") => Profile::Cartesian,
        Some("1") => Profile::TransverseHigh,
        Some("lowest") => Profile::TransverseLow,
        _ => return Err("transverse vector mode must be 0, 1, or lowest".into()),
    };
    let refine = std::env::var_os("ADYNKRA_FK_X5_GAUGE_REFINEMENT").is_some_and(|v| v=="1");
    let exact_source_export = std::env::var_os("ADYNKRA_FK_X5_EXACT_SOURCE_EXPORT").is_some_and(|v| v=="1");
    if exact_source_export && !refine {
        return Err("exact source export requires the checked refinement stream".into());
    }
    if (refine || transverse!=Profile::Cartesian)
        && args[1]!="adynkra-11d-second-momentum-p3-gpu-physical-x5-all-weyl-stream" {
        return Err("gauge refinement uses the three-band physical X5 resident stream".into());
    }
    if refine && transverse!=Profile::Cartesian {
        return Err("choose refinement or a stand-alone transverse stream, not both".into());
    }
    let input_scale = if physical_x5 { 8 } else { 1 };
    let symbols: &[Symbol] = match args[1].as_str() {
        "adynkra-11d-second-momentum-p3-gpu-cubic-stream" => &[Symbol::Cubic],
        "adynkra-11d-second-momentum-p3-gpu-leading-stream"
        | "adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream" => &[Symbol::Leading],
        "adynkra-11d-second-momentum-p3-gpu-joint-stream"
        | "adynkra-11d-second-momentum-p3-gpu-physical-x5-stream" => {
            &[Symbol::Leading, Symbol::Cubic]
        }
        "adynkra-11d-second-momentum-p3-gpu-physical-x5-quartic-stream" => &[Symbol::Quartic],
        "adynkra-11d-second-momentum-p3-gpu-physical-x5-all-weyl-stream" => {
            &[Symbol::Leading, Symbol::Cubic, Symbol::Quartic]
        }
        _ => return Err("invalid hook symbol stream".into()),
    };
    let groups = parse_group_list(&args[2])?;
    let support = match std::env::var("ADYNKRA_FK_X5_SUPPORT_COLUMNS") {
        Ok(input) => {
            if !refine { return Err("support filtering is only for gauge refinement".into()); }
            let requested=input.split(',').map(str::parse::<usize>)
                .collect::<Result<Vec<_>,_>>().map_err(|_| "invalid support column list")?;
            let set = requested.iter().copied().collect::<BTreeSet<_>>();
            let mut allowed=BTreeSet::new();
            for &group in &groups {
                allowed.extend(P3ProductionJobKey::new(group, 0)?.global_ordinals()?);
            }
            if set.len()!=requested.len() || !set.is_subset(&allowed) {
                return Err("duplicate or unscheduled support column".into());
            }
            Some(set)
        }
        Err(std::env::VarError::NotPresent) => None,
        Err(_) => return Err("invalid support column encoding".into()),
    };
    let resident_leading =
        std::env::var_os("ADYNKRA_GPU_RESIDENT_LEADING_HOOK").is_some_and(|v| v == "1");
    let resident_cubic =
        std::env::var_os("ADYNKRA_GPU_RESIDENT_CUBIC_HOOK").is_some_and(|v| v == "1");
    let canonical_resident_leading = match std::env::var("ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING") {
        Ok(v) if v == "1" => true,
        Ok(v) if v == "0" => false,
        Err(std::env::VarError::NotPresent) => false,
        _ => return Err("resident canonical leading mode must be 0 or 1".into()),
    };
    let canonical_resident_cubic = match std::env::var("ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC") {
        Ok(v) if v == "1" => true,
        Ok(v) if v == "0" => false,
        Err(std::env::VarError::NotPresent) => false,
        _ => return Err("resident canonical cubic mode must be 0 or 1".into()),
    };
    if canonical_resident_cubic
        && (args[1] != "adynkra-11d-second-momentum-p3-gpu-cubic-stream"
            || !resident_cubic || resident_leading || canonical_resident_leading)
    {
        return Err("resident canonical cubic requires the canonical cubic-only command and flag".into());
    }
    let canonical_cubic_block = match std::env::var("ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK") {
        Ok(v) if v == "1" && canonical_resident_cubic => true,
        Ok(v) if v == "0" => false,
        Err(std::env::VarError::NotPresent) => false,
        _ => return Err("canonical cubic block mode requires resident canonical cubic".into()),
    };
    let canonical_cubics = match std::env::var("ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES") {
        Ok(v) if canonical_cubic_block && !v.is_empty() => {
            let ids = v.split(',').map(str::parse::<usize>).collect::<Result<Vec<_>,_>>()
                .map_err(|_| "bad canonical cubic triple list")?;
            if ids.iter().any(|&i| i >= CUBIC_MONOMIAL_COUNT)
                || !ids.windows(2).all(|w| w[0] < w[1])
            {
                return Err("canonical cubic triples must be strictly increasing in 0..286".into());
            }
            Some(ids)
        }
        Ok(_) => return Err("cubic triple projection requires canonical resident cubic blocks".into()),
        Err(std::env::VarError::NotPresent) => None,
        _ => return Err("invalid canonical cubic triple environment".into()),
    };
    let cubic_pairs = canonical_cubics.as_deref().map(cubic_projection_source_pairs);
    if canonical_resident_leading
        && (args[1] != "adynkra-11d-second-momentum-p3-gpu-leading-stream"
            || !resident_leading || resident_cubic)
    {
        return Err("resident canonical leading requires the canonical leading-only command and flag".into());
    }
    let canonical_pairs = match std::env::var("ADYNKRA_GPU_CANONICAL_LEADING_PAIRS") {
        Ok(v) => {
            if !canonical_resident_leading || v.is_empty() {
                return Err("momentum-pair projection requires resident canonical leading".into());
            }
            let ids = v.split(',').map(str::parse::<usize>).collect::<Result<Vec<_>,_>>()
                .map_err(|_| "bad canonical momentum-pair list")?;
            if ids.iter().any(|&i|i>=66) || !ids.windows(2).all(|w|w[0]<w[1]) {
                return Err("canonical momentum-pair list must be strictly increasing in 0..66".into());
            }
            Some(ids)
        }
        Err(std::env::VarError::NotPresent) => None,
        Err(_) => return Err("invalid canonical momentum-pair environment".into()),
    };
    let support_pairs = canonical_pairs.as_ref().or(cubic_pairs.as_ref());
    let prune_canonical_words = match std::env::var("ADYNKRA_GPU_PRUNE_CANONICAL_WORDS") {
        Ok(v) if v == "1" && support_pairs.is_some() => true,
        Ok(v) if v == "0" => false,
        Err(std::env::VarError::NotPresent) => false,
        _ => return Err("word pruning requires a projected canonical resident mode".into()),
    };
    let compact_resident_leading = match std::env::var("ADYNKRA_GPU_COMPACT_RESIDENT_LEADING") {
        Ok(v) if v == "1" && canonical_resident_leading && canonical_pairs.is_some() => true,
        Ok(v) if v == "0" => false,
        Err(std::env::VarError::NotPresent) => false,
        _ => return Err("compact resident leading requires the projected canonical mode".into()),
    };
    let resident_quartic = symbols.contains(&Symbol::Quartic);
    let resident = resident_leading || resident_cubic || resident_quartic;
    if (refine || transverse!=Profile::Cartesian) && !(resident_leading && resident_cubic) {
        return Err("gauge refinement requires both resident leading and cubic flags".into());
    }
    let bands: Vec<(Profile,Symbol)> = if refine {
        std::iter::once((Profile::Cartesian,Symbol::Quartic))
            .chain([Profile::ScalarFormsLow,Profile::TransverseLow].into_iter()
                   .flat_map(|profile| symbols.iter().map(move |&symbol| (profile,symbol))))
            .collect()
    } else {
        symbols.iter().map(|&symbol| (transverse,symbol)).collect()
    };
    if resident
        && (!(physical_x5 || canonical_resident_leading || canonical_resident_cubic)
            || resident_leading != symbols.contains(&Symbol::Leading)
            || resident_cubic != symbols.contains(&Symbol::Cubic)
            || !std::env::var_os("ADYNKRA_GPU_CACHE_PREPARED_PBW").is_some_and(|v| v == "1")
            || (resident_leading
                && !std::env::var_os("ADYNKRA_GPU_SPARSE_LEADING_HOOK").is_some_and(|v| v == "2")))
    {
        return Err(
            "resident contraction requires a checked profile, matching flags, PBW cache and leading striped mode 2"
                .into(),
        );
    }
    let maps = Path::new(&args[3]);
    let out = Path::new(&args[4]);
    if std::env::var_os("ADYNKRA_GPU_CANONICAL_PAIR_PREFLIGHT").is_some_and(|v|v=="1") {
        let pairs=support_pairs.ok_or("reciprocal support preflight requires canonical pairs")?;
        if args.get(5).is_some_and(|v|v!="all") {
            return Err("reciprocal support preflight covers all source words".into());
        }
        return canonical_reciprocal_support(&groups,maps,out,pairs);
    }
    let range = match args.get(5).map(String::as_str) {
        None | Some("all") => None,
        Some(arg) => {
            let (begin, end) = arg.split_once(':').ok_or("invalid word range")?;
            Some((
                begin.parse::<usize>().map_err(|_| "bad start word")?,
                end.parse::<usize>().map_err(|_| "bad end word")?,
            ))
        }
    };
    let device = args
        .get(6)
        .map_or(Ok(0), |v| v.parse::<i32>())
        .map_err(|_| "bad device")?;
    let device_cap = args
        .get(7)
        .map_or(Ok(6 * GIB), |v| v.parse::<u64>())
        .map_err(|_| "bad memory cap")?;
    // The canonical two-sector cubic plan reserves 32 signed stripes. At
    // three columns those stripes plus its eight million plan entries exceed
    // the half-GiB allowance used by the much smaller physical X5 plan.
    let contraction_cap = if canonical_resident_cubic { 3 * GIB / 4 } else { GIB / 2 };
    let lower_cap = device_cap
        .checked_sub(bands.len() as u64 * contraction_cap + GIB / 2)
        .filter(|&v| v >= GIB)
        .ok_or(
            "device cap must reserve workspace for CUDA context, lowering and hook contraction",
        )?;
    let execution = GroupExecutionConfig::from_environment()?;
    let readout_digest = if physical_x5 {
        let row = crate::eleven_dimensional_physical_curvature::physical_highest_hook_readout::
            physical_x5_highest_binding()?;
        let mut hash = Sha256::new();
        hash.update(b"11d-primal-physical-x5-highest-row-v1\0");
        for (coordinate, value) in row.cartesian_covector {
            hash.update((coordinate as u64).to_le_bytes());
            for x in [value.real, value.imaginary] {
                hash.update(x.numer().to_le_bytes());
                hash.update(x.denom().to_le_bytes());
            }
        }
        Some(format!("{:x}", hash.finalize()))
    } else {
        None
    };
    let outputs = bands
        .iter()
        .map(|&(profile,symbol)| {
            if refine {
                out.join(profile.name()).join(symbol.name())
            } else if symbols.len() == 1 {
                out.to_owned()
            } else {
                out.join(symbol.name())
            }
        })
        .collect::<Vec<_>>();
    for root in &outputs {
        fs::create_dir_all(root).map_err(|e| e.to_string())?;
    }
    let mut common = Vec::<CubicSketchPlan>::with_capacity(bands.len());
    let mut static_sha = String::new();
    for (slot, prime) in GPU_FX_PRIMES.into_iter().enumerate() {
        let mut previous_profile=None;
        let mut data=None;
        for (index, &(profile,symbol)) in bands.iter().enumerate() {
            if previous_profile!=Some(profile) {
                data=Some(match profile {
                    Profile::TransverseHigh=>ModularFxStaticData::build_physical_x5_transverse(prime,false)?,
                    Profile::TransverseLow=>ModularFxStaticData::build_physical_x5_transverse(prime,true)?,
                    Profile::ScalarFormsLow=>ModularFxStaticData::build_physical_x5_lowest_scalar_forms(prime)?,
                    Profile::Cartesian if physical_x5=>ModularFxStaticData::build_physical_x5_highest(prime)?,
                    Profile::Cartesian=>ModularFxStaticData::build(prime)?,
                });
                previous_profile=Some(profile);
            }
            let data=data.as_ref().unwrap();
            if slot==0 && index==0 {
                static_sha=data.semantic_sha256().to_owned();
            }
            let plan = symbol.build(data)?;
            if slot == 0 {
                common.push(plan);
            } else if common[index] != plan {
                return Err(format!("no common three-prime {} plan", symbol.name()));
            }
        }
    }
    let digests = bands
        .iter()
        .zip(&common)
        .map(|(&(_,s), c)| plan_sha(s, c))
        .collect::<Vec<_>>();
    if canonical_resident_leading
        && (digests.len() != 1
            || digests[0] != "dbf9090328db81486dd3f2c158591f97fba3673bb44bdbc12c09c72ee24dff6e")
    {
        return Err("resident canonical leading integer plan changed".into());
    }
    if canonical_resident_cubic
        && (digests.len() != 1
            || digests[0] != "75258fc7efe409f86fac83ba2939f2d9c0d690245ac3ff43002426a5719f0be6")
    {
        return Err("resident canonical cubic integer plan changed".into());
    }
    for ((&(profile,symbol), plan), digest) in bands.iter().zip(&common).zip(&digests) {
        println!(
            "{}",
            serde_json::json!({
                "event":format!("{}_plan_ready", symbol.name()), "schema":profile.schema(symbol,physical_x5),
                "plan_sha256":digest, "entries":plan.entries.len(), "physical_x5_readout_sha256":readout_digest,
                "source_gauge_profile":profile.name(),
            })
        );
    }
    for group in groups {
        let started = Instant::now();
        let frozen_ordinals = P3ProductionJobKey::new(group, 0)?.global_ordinals()?;
        let ordinals: Vec<_> = frozen_ordinals.iter().copied()
            .filter(|i| support.as_ref().is_none_or(|s| s.contains(i))).collect();
        if ordinals.is_empty() { continue; }
        let runtime = GroupRuntimeIdentity {
            prime: GPU_FX_PRIMES[0],
            static_semantic_sha256: static_sha.clone(),
            flat_plan_sha256: digests[0].clone(),
        };
        let full = ordinals.iter().all(|&i| i < 53);
        let source = if full {
            prepare_full_cuda_column_group(&frozen_ordinals, maps, runtime)?
        } else {
            let (tranche, offset) = if ordinals.iter().all(|&i| (53..62).contains(&i)) {
                (GpuFxTranche::Two0001, 53)
            } else if ordinals.iter().all(|&i| i >= 62) {
                (GpuFxTranche::Three0001, 62)
            } else {
                return Err("cubic group crosses tranche boundaries".into());
            };
            prepare_cuda_column_group(
                tranche,
                &frozen_ordinals.iter().map(|i| i - offset).collect::<Vec<_>>(),
                runtime,
            )?
        };
        let source = if ordinals!=frozen_ordinals { restrict_prepared_group(source,&ordinals)? } else {source};
        if source.ordered_global_ordinals != ordinals {
            return Err("source group order changed".into());
        }
        let max_word = source.pbw_word_count;
        let (begin, end) = range.unwrap_or((0, max_word));
        if begin >= end || end > max_word {
            return Err(format!(
                "invalid range for group {group} ({max_word} words)"
            ));
        }
        let paths = bands
            .iter()
            .zip(&outputs)
            .map(|(&(_,symbol), root)| {
                let name = format!("{}-g{group:02}-w{begin:05}-{end:05}", symbol.name());
                let rows = root.join(format!("{name}.rows"));
                let json = root.join(format!("{name}.json"));
                if rows.exists() || json.exists() {
                    return Err(format!("{name} already exists"));
                }
                Ok((rows, json))
            })
            .collect::<Result<Vec<_>, String>>()?;
        let width = source.active_columns;
        if exact_source_export && (width != 1 || begin != 0 || end != max_word) {
            return Err("exact source export requires one complete column per group".into());
        }
        if exact_source_export && prune_canonical_words {
            return Err("exact full source export cannot omit projection-invisible words".into());
        }
        let source_setup_started = Instant::now();
        let lane_adapter = PersistentGroupLaneAdapter::new(
            &source,
            device,
            lower_cap,
            execution.per_lane_host_staging_cap_bytes,
            execution.download_chunk_terms,
            full.then_some(maps),
        )?;
        let source_setup_ms = source_setup_started.elapsed().as_secs_f64() * 1000.0;
        let mut gpu = bands
            .iter()
            .zip(&common)
            .map(|(&(profile,symbol), plan)| {
                CudaStream::new_mode(
                    plan,
                    symbol,
                    device,
                    width,
                    if resident {
                        1
                    } else {
                        execution.max_union_keys_per_batch
                    },
                    contraction_cap,
                    profile,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut coefficients = Vec::new();
        let mut hashes = vec![Sha256::new(); width];
        for h in &mut hashes {
            h.update(GPU_FX_SCHEMA.as_bytes());
            if prune_canonical_words {
                let indices = if let Some(cubics) = &canonical_cubics {
                    h.update(b"\0projected-cubic-active-word-source-terms-v1\0");
                    cubics
                } else {
                    h.update(b"\0projected-active-word-source-terms-v1\0");
                    canonical_pairs.as_ref().unwrap()
                };
                for &index in indices {
                    h.update((index as u64).to_le_bytes());
                }
                h.update(b"\0");
            } else {
                h.update(b"\0streamed-source-terms-v1\0");
            }
        }
        let mut raw = vec![0_u64; width];
        let mut keys = 0_u64;
        let mut gpu_ms = vec![0.0_f64; bands.len()];
        let ident = source_group_identity_sha256(&source);
        let traversal_started = Instant::now();
        let mut resident_components = Vec::new();
        let mut projected_word_support = Vec::new();
        let mut export = if exact_source_export {
            let path=out.join(format!("exact-source-column-{:02}.bin", ordinals[0]));
            Some(BufWriter::with_capacity(1<<20, OpenOptions::new().write(true)
                .create_new(true).open(path).map_err(|e| e.to_string())?))
        } else {None};
        let mut export_error=None;
        let (next_word, union_batches) = if resident {
            for (lane, &ordinal) in ordinals.iter().enumerate() {
                let mut spans = vec![(begin, end)];
                let supported = if prune_canonical_words {
                    let (reciprocal, weights) = canonical_reciprocal_words(ordinal, maps)?;
                    if reciprocal != source.reciprocal_map_sha256 || weights.len() != max_word {
                        return Err("projected word support source identity changed".into());
                    }
                    let pairs = support_pairs.unwrap();
                    let kept = (begin..end).map(|w| canonical_word_has_pair(&weights[w], pairs)
                        .map(|active| active.then_some(w)))
                        .collect::<Result<Vec<_>, _>>()?.into_iter().flatten().collect::<Vec<_>>();
                    spans.clear();
                    for &word in &kept {
                        match spans.last_mut() {
                            Some((_, e)) if *e == word => *e += 1,
                            _ => spans.push((word, word + 1)),
                        }
                    }
                    projected_word_support.push(serde_json::json!({
                        "ordinal":ordinal, "retained_word_ordinals":kept,
                        "all_reciprocal_weights_sha256":format!("{:x}", Sha256::digest(
                            serde_json::to_vec(&weights).map_err(|e| e.to_string())?)),
                    }));
                    Some(weights)
                } else {
                    None
                };
                let mut components = 0_u64;
                for (span_begin, span_end) in spans {
                let (new_components, terms) = lane_adapter.visit_resident_range(
                    lane,
                    ordinal,
                    span_begin,
                    span_end,
                    |word, view, momentum| {
                        if let Some(weights) = &supported {
                            if weights[word].as_slice() != momentum {
                                return Err("selected active word reciprocal weights changed".into());
                            }
                        }
                        for (stream, elapsed) in gpu.iter_mut().zip(&mut gpu_ms) {
                            *elapsed += f64::from(stream.push_resident(
                                lane,
                                &view,
                                momentum,
                                input_scale,
                            )?);
                        }
                        if word == begin || word + 1 == end || (word + 1) % 32 == 0 {
                            println!(
                                "{}",
                                serde_json::json!({"event":"resident_hook_word",
                                "group":group, "lane":lane, "word":word})
                            );
                        }
                        Ok(())
                    },
                    |bytes| {
                        hashes[lane].update(bytes);
                        if let Some(f)=&mut export {
                            if export_error.is_none() { export_error=f.write_all(bytes).err(); }
                        }
                    },
                )?;
                    components = components.checked_add(new_components).ok_or("resident component overflow")?;
                    raw[lane] = raw[lane].checked_add(terms).ok_or("resident term overflow")?;
                }
                resident_components.push(components);
            }
            (end, 0)
        } else {
            let result = orchestrate_group_words_with_batch_observer(
                &source,
                &source.group_id,
                GroupWordOrchestrationConfig {
                    start_word_ordinal: begin,
                    end_word_ordinal_exclusive: end,
                    first_global_batch_ordinal: 0,
                    raw_batch_term_cap_per_lane: execution.raw_batch_terms_per_lane,
                    max_union_keys_per_batch: execution.max_union_keys_per_batch,
                    aggregate_host_payload_cap_bytes: execution.aggregate_host_payload_cap_bytes,
                },
                &|lane, local, global, copy, word, emit| {
                    lane_adapter.run_lane_word(lane, local, global, copy, word, emit)
                },
                |lane, _, terms| {
                    raw[lane] = raw[lane]
                        .checked_add(terms.len() as u64)
                        .ok_or("source term count overflow")?;
                    let mut bytes = [0_u8; 23];
                    for t in terms {
                        bytes[0..2].copy_from_slice(&t.momentum_pair);
                        bytes[2] = t.free_spinor;
                        bytes[3..7].copy_from_slice(&t.exterior_mask.to_le_bytes());
                        bytes[7..23].copy_from_slice(&t.coefficient.to_le_bytes());
                        hashes[lane].update(bytes);
                    }
                    Ok(())
                },
                |_, _, batch| {
                    keys = keys
                        .checked_add(batch.keys.len() as u64)
                        .ok_or("key count overflow")?;
                    gpu[0].prepare(&batch, &mut coefficients, input_scale)?;
                    for (stream, ms) in gpu.iter_mut().zip(&mut gpu_ms) {
                        *ms += f64::from(stream.push(&batch.keys, &coefficients)?);
                    }
                    Ok(())
                },
                |word, _| {
                    println!(
                        "{}",
                        serde_json::json!({"event":"hook_word_complete","symbols":symbols.iter().map(|s|s.name()).collect::<Vec<_>>(),"group":group,"word":word})
                    );
                    Ok(())
                },
            )?;
            (result.next_word_ordinal, result.next_global_batch_ordinal)
        };
        if let Some(mut f)=export {
            if let Some(error)=export_error {return Err(error.to_string());}
            f.flush().and_then(|_| f.get_ref().sync_all()).map_err(|e| e.to_string())?;
        }
        let traversal_ms = traversal_started.elapsed().as_secs_f64() * 1000.0;
        let lowering = lane_adapter.summaries()?;
        let gpu_lowering_ms = lowering
            .iter()
            .map(|lane| lane.gpu_milliseconds)
            .sum::<f64>();
        let source_sha = hashes
            .into_iter()
            .enumerate()
            .map(|(lane, h)| {
                let mut outer = Sha256::new();
                outer.update(GPU_FX_SCHEMA.as_bytes());
                if prune_canonical_words {
                    outer.update(if canonical_cubics.is_some() {
                        &b"\0bounded-projected-cubic-active-word-source-v1\0"[..]
                    } else {
                        &b"\0bounded-projected-active-word-source-v1\0"[..]
                    });
                } else {
                    outer.update(b"\0bounded-streamed-source-v1\0");
                }
                outer.update((ordinals[lane] as u64).to_le_bytes());
                outer.update(source.source_dynkin_label.as_bytes());
                outer.update((source.ordered_source_copies[lane] as u64).to_le_bytes());
                outer.update(raw[lane].to_le_bytes());
                outer.update(h.finalize());
                format!("{:x}", outer.finalize())
            })
            .collect::<Vec<_>>();
        for (index, stream) in gpu.into_iter().enumerate() {
            let (profile,symbol) = bands[index];
            let (rows_path, json_path) = &paths[index];
            let rows = stream.read()?;
            let mut row_hash = Sha256::new();
            atomic_new(rows_path, |output| {
                for v in &rows {
                    let mut bytes = [0_u8; 8];
                    bytes[..4].copy_from_slice(&v.real.to_le_bytes());
                    bytes[4..].copy_from_slice(&v.imaginary.to_le_bytes());
                    output.write_all(&bytes)?;
                    row_hash.update(bytes);
                }
                Ok(())
            })?;
            let mut report = serde_json::json!({
            "event":format!("{}_shard_published",symbol.name()), "schema":profile.schema(symbol,physical_x5), "group":group,
            "word_start":begin, "word_end_exclusive":end, "word_count_total":max_word,
            "next_word":next_word, "union_batches":union_batches,
            "source_group_sha256":ident, "source_pbw_plan_sha256":source.pbw_plan_sha256,
            "source_sha256_by_lane":source_sha, "raw_terms_by_lane":raw, "union_keys_total":keys,
            "plan_sha256":digests[index], "ordinals":ordinals, "primes":GPU_FX_PRIMES,
            "physical_x5_readout_sha256":readout_digest,
            "integer_plan_input_scale":input_scale,
            "row_layout":"prime-column-row-gaussian-u32-le",
            "source_gauge_profile":profile.name(),
            "source_reciprocal_sha256":source.reciprocal_map_sha256,
            "source_momentum_chart":if std::env::var_os("ADYNKRA_FK_B5_10001_CORRECTED").is_some_and(|s| s=="1")
                && ordinals.iter().all(|&o|(15..=22).contains(&o)) {"corrected-B5-10001"} else {"default"},
            "active_rows_per_column":profile.rows(symbol),
            "frozen_group_ordinals":frozen_ordinals,
            "fused_gauge_refinement":refine,
            "rows_per_column":symbol.rows(), "rows_sha256":format!("{:x}",row_hash.finalize()),
            "nonzero":rows.iter().filter(|v| !v.is_zero()).count(),
            "cuda_kernel_ms":gpu_ms[index], "wall_ms":started.elapsed().as_secs_f64()*1000.0,
            "source_setup_ms":source_setup_ms, "source_traversal_ms":traversal_ms,
            "cuda_lowering_ms_all_lanes":gpu_lowering_ms,
            "prepared_pbw_cache":std::env::var_os("ADYNKRA_GPU_CACHE_PREPARED_PBW").is_some_and(|v|v=="1"),
            "resident_leading_hook":resident_leading,
            "canonical_momentum_pair_projection":canonical_pairs,
            "resident_cubic_hook":resident_cubic,
            "resident_quartic_hook":resident_quartic,
            "integer_plan_denominator":if symbol==Symbol::Quartic {QUARTIC_INTEGER_DENOMINATOR} else {super::p3_weyl_hook_response::CUBIC_PLAN_DENOMINATOR},
            "resident_terminal_components_by_lane":resident_components,
            });
            if prune_canonical_words {
                report["projected_active_word_support"] = serde_json::json!(projected_word_support);
                report["source_transcript_scope"] = serde_json::json!("projected-active-words");
            }
            if compact_resident_leading {
                report["compact_resident_leading_hook"] = serde_json::json!(true);
            }
            if canonical_resident_cubic {
                report["canonical_resident_cubic_hook"] = serde_json::json!(true);
            }
            if canonical_cubic_block {
                report["canonical_cubic_block_hook"] = serde_json::json!(true);
            }
            if let Some(cubics) = &canonical_cubics {
                report["canonical_cubic_projection"] = serde_json::json!(cubics);
                report["canonical_cubic_source_pairs"] = serde_json::json!(cubic_pairs);
            }
            atomic_new(json_path, |output| {
                serde_json::to_writer(output, &report).map_err(std::io::Error::other)
            })?;
            println!("{report}");
        }
    }
    Ok(())
}
