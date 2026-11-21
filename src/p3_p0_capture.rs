//! Collect the genuine leading source at the selected null momentum.
//! No X5 or other outgoing row is used in this worker.
use super::*;
use std::collections::BTreeMap;

unsafe extern "C" {
    fn fk_p0_collect_open(device: i32, bits: u32, err: *mut c_char, cap: usize) -> *mut c_void;
    fn fk_p0_collect_push(
        p: *mut c_void,
        source: *const c_void,
        n: u32,
        device: i32,
        coeff: i64,
        err: *mut c_char,
        cap: usize,
    ) -> i32;
    fn fk_p0_collect_finish(
        p: *mut c_void,
        dst: *mut *const c_void,
        n: *mut u64,
        err: *mut c_char,
        cap: usize,
    ) -> i32;
    fn fk_p0_collect_download(
        p: *const c_void,
        dst: *mut c_void,
        n: u64,
        err: *mut c_char,
        cap: usize,
    ) -> i32;
    fn fk_p0_collect_close(p: *mut c_void);
}

#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Row {
    key: u64,
    values: [u32; 3],
    reserved: u32,
}
const _: () = assert!(std::mem::size_of::<Row>() == 24);
struct Collector(NonNull<c_void>);
const P0_TABLE_LOG2: u32 = 24;
impl Collector {
    fn new(device: i32) -> Result<Self, String> {
        let mut e = [0; 512];
        // The constrained highest p0 slice has 6,703,468 possible
        // (free spinor, 12-form mask) keys, independently counted.
        let p = unsafe { fk_p0_collect_open(device, P0_TABLE_LOG2, e.as_mut_ptr(), e.len()) };
        NonNull::new(p).map(Self).ok_or_else(|| {
            unsafe { CStr::from_ptr(e.as_ptr()) }
                .to_string_lossy()
                .into_owned()
        })
    }
    fn push(&mut self, t: ResidentTerminalView<'_>, c: i64) -> Result<(), String> {
        if t.count == 0 {
            return Ok(());
        }
        let mut e = [0; 512];
        let s = unsafe {
            fk_p0_collect_push(
                self.0.as_ptr(),
                t.entries,
                t.count,
                t.device,
                c,
                e.as_mut_ptr(),
                e.len(),
            )
        };
        check(s, &e)
    }
    fn finish(&mut self) -> Result<Vec<Row>, String> {
        let mut e = [0; 512];
        let mut p = std::ptr::null();
        let mut n = 0;
        let s = unsafe {
            fk_p0_collect_finish(self.0.as_ptr(), &mut p, &mut n, e.as_mut_ptr(), e.len())
        };
        check(s, &e)?;
        if n > 1u64 << P0_TABLE_LOG2 {
            return Err("invalid compact count".into());
        }
        let mut out = vec![Row::default(); n as usize];
        let s = unsafe {
            fk_p0_collect_download(p, out.as_mut_ptr().cast(), n, e.as_mut_ptr(), e.len())
        };
        check(s, &e)?;
        out.sort_unstable_by_key(|r| r.key);
        if out.windows(2).any(|w| w[0].key >= w[1].key) {
            return Err("duplicated compact key".into());
        }
        Ok(out)
    }
}
impl Drop for Collector {
    fn drop(&mut self) {
        unsafe {
            fk_p0_collect_close(self.0.as_ptr());
        }
    }
}

#[derive(serde::Deserialize)]
struct Schedule {
    schema: String,
    momentum_pair_retained: [u8; 2],
    retained_capture_words: usize,
    columns: Vec<ScheduledCol>,
    channel_plans: BTreeMap<String, ChannelPlan>,
}
#[derive(serde::Deserialize)]
struct ScheduledCol {
    global_ordinal: usize,
    channel: String,
    authored_word_count: usize,
    retained_word_count: usize,
    recoupling_sha256: String,
}
#[derive(serde::Deserialize)]
struct ChannelPlan {
    full_count: usize,
    words: Vec<SelectedWord>,
    recoupling_sha256: String,
}
#[derive(serde::Deserialize, serde::Serialize)]
struct SelectedWord {
    word_ordinal: usize,
    roots: Vec<u8>,
    coefficient: i64,
}

pub(super) fn command(args: &[String]) -> Result<(), String> {
    if !(6..=8).contains(&args.len()) {
        return Err(
            "usage: ...-gpu-p0-capture GROUPS MAPS OUT SCHEDULE [DEVICE] [LOWERING_CAP_BYTES]"
                .into(),
        );
    }
    if std::env::var("ADYNKRA_FK_B5_10001_CORRECTED").as_deref() != Ok("1")
        || std::env::var("ADYNKRA_GPU_CACHE_PREPARED_PBW").as_deref() != Ok("1")
    {
        return Err("requires corrected 10001 and the checked prepared PBW cache".into());
    }
    let groups = parse_group_list(&args[2])?;
    let maps = Path::new(&args[3]);
    let out = Path::new(&args[4]);
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let sch = fs::read(&args[5]).map_err(|e| e.to_string())?;
    let sha = format!("{:x}", Sha256::digest(&sch));
    // Bind the complete exact schedule, including the skipped words.
    const CHECKED_SCHEDULE: &str =
        "9d1c46945c353854b3e5361a09ac538e6e3708c3adbd7f03afe59c5a8c4762b9";
    if sha != CHECKED_SCHEDULE {
        return Err("uncertified pure p0 source schedule".into());
    }
    let schedule: Schedule = serde_json::from_slice(&sch).map_err(|e| e.to_string())?;
    if schedule.schema != "11d-ordinary-weyl-highest-null-source-schedule-v2-corrected-10001"
        || schedule.momentum_pair_retained != [0, 0]
        || schedule.columns.len() != 77
        || schedule.retained_capture_words != 2177
    {
        return Err("invalid exact p0 schedule".into());
    }
    let device = args
        .get(6)
        .map_or(Ok(0), |x| x.parse::<i32>())
        .map_err(|_| "bad device")?;
    let cap = args
        .get(7)
        .map_or(Ok(10 * GIB), |x| x.parse::<u64>())
        .map_err(|_| "bad memory cap")?;
    let primes = GPU_FX_PRIMES.map(u128::from);
    let modulus = primes.iter().product::<u128>();
    let m = primes.map(|p| modulus / p);
    let inv = std::array::from_fn::<_, 3, _>(|i| {
        u128::from(super::super::inverse_mod(
            (m[i] % primes[i]) as u32,
            primes[i] as u32,
        ))
    });
    for group in groups {
        let started = Instant::now();
        let ord = P3ProductionJobKey::new(group, 0)?.global_ordinals()?;
        let full = ord.iter().all(|&x| x < 53);
        let runtime = GroupRuntimeIdentity {
            prime: GPU_FX_PRIMES[0],
            static_semantic_sha256: sha.clone(),
            flat_plan_sha256: sha.clone(),
        };
        let checked = if full {
            prepare_full_cuda_column_group(&ord, maps, runtime)?
        } else if ord.iter().all(|&x| (53..62).contains(&x)) {
            prepare_cuda_column_group(
                GpuFxTranche::Two0001,
                &ord.iter().map(|x| x - 53).collect::<Vec<_>>(),
                runtime,
            )?
        } else if ord.iter().all(|&x| x >= 62) {
            prepare_cuda_column_group(
                GpuFxTranche::Three0001,
                &ord.iter().map(|x| x - 62).collect::<Vec<_>>(),
                runtime,
            )?
        } else {
            return Err("unexpected mixed p0 group".into());
        };
        let adapter = PersistentGroupLaneAdapter::new(
            &checked,
            device,
            cap,
            128 << 20,
            4096,
            full.then_some(maps),
        )?;
        println!(
            "{}",
            serde_json::json!({"event":"p0_group_start","group":group,"ordinals":ord})
        );
        for (lane, &column) in ord.iter().enumerate() {
            let c = &schedule.columns[column];
            let p = &schedule.channel_plans[&c.channel];
            if c.global_ordinal != column
                || p.full_count != checked.pbw_word_count
                || c.authored_word_count != p.full_count
                || c.retained_word_count != p.words.len()
                || p.recoupling_sha256 != c.recoupling_sha256
                || p.recoupling_sha256 != checked.reciprocal_map_sha256
            {
                return Err(format!(
                    "column {column}: schedule/producer binding mismatch ({} vs {})",
                    p.recoupling_sha256, checked.reciprocal_map_sha256
                ));
            }
            let mut collector = Collector::new(device)?;
            let mut terminal_count = 0u64;
            for w in &p.words {
                let (n, _) = adapter.visit_resident_device_only(
                    lane,
                    column,
                    w.word_ordinal,
                    w.word_ordinal + 1,
                    |i, t, q| {
                        let a = q
                            .iter()
                            .filter(|x| x.0 == [0, 0])
                            .try_fold(0i64, |n, x| n.checked_add(x.1))
                            .ok_or("reciprocal weight overflow")?;
                        if i != w.word_ordinal || a != w.coefficient || a == 0 {
                            return Err("wrong terminal weight for selected p0 word".into());
                        }
                        collector.push(t, a)
                    },
                )?;
                terminal_count = terminal_count
                    .checked_add(n)
                    .ok_or("terminal count overflow")?;
            }
            let rows = collector.finish()?;
            let mut h = Sha256::new();
            let name = format!("exact-source-column-{column:02}");
            atomic_new(&out.join(format!("{name}.bin")), |f| {
                for r in &rows {
                    if r.key >> 32 >= 32
                        || (r.key as u32).count_ones() != 12
                        || r.reserved != 0
                        || r.values.iter().zip(GPU_FX_PRIMES).any(|(&v, p)| v >= p)
                    {
                        return Err(std::io::Error::other("malformed compact residue row"));
                    }
                    let x = (0..3)
                        .map(|i| m[i] * (u128::from(r.values[i]) * inv[i] % primes[i]))
                        .sum::<u128>()
                        % modulus;
                    let x = if x > modulus / 2 {
                        x as i128 - modulus as i128
                    } else {
                        x as i128
                    };
                    let mut row = [0u8; 23];
                    row[2] = (r.key >> 32) as u8;
                    row[3..7].copy_from_slice(&(r.key as u32).to_le_bytes());
                    row[7..].copy_from_slice(&x.to_le_bytes());
                    h.update(row);
                    f.write_all(&row)?;
                }
                Ok(())
            })?;
            let result = serde_json::json!({"schema":"11d-device-collected-pure-p0-source-v1","column":column,
                "group":group,"primes":GPU_FX_PRIMES,"momentum_pair":[0,0],
                "raw_visited_terminal_terms":terminal_count,"compact_terms":rows.len(),
                "schedule_sha256":sha,"source_group_sha256":source_group_identity_sha256(&checked),
                "producer_pbw_plan_sha256":checked.pbw_plan_sha256,
                "producer_reciprocal_sha256":checked.reciprocal_map_sha256,
                "retained_word_ordinals":p.words.iter().map(|w|w.word_ordinal).collect::<Vec<_>>(),
                "rows_sha256":format!("{:x}",h.finalize()),"wall_seconds_from_group_start":started.elapsed().as_secs_f64(),
                "scope":"CRT encoding of three residues. No characteristic-zero reconstruction is claimed."});
            atomic_new(&out.join(format!("{name}.json")), |f| {
                f.write_all(&serde_json::to_vec_pretty(&result).unwrap())
            })?;
            println!("{result}");
        }
    }
    Ok(())
}
