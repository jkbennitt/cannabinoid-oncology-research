use crate::screening::tanimoto_popcount_simd;
use anyhow::{Context, Result, bail};
use memmap2::Mmap;
use rayon::prelude::*;
use std::fs::{self, File};
use std::io::Write as _;
use std::path::Path;

const CNFP_MAGIC: &[u8; 8] = b"CNFP2048";
const CNFP_VERSION: u32 = 1;
const CNFP_HEADER_LEN: usize = 128;
const CNFP_WORDS_PER_FP: usize = 32;
const CNFP_FP_BYTES: usize = CNFP_WORDS_PER_FP * 8;
const CNFP_OFFSETS_COUNT: usize = CNFP_WORDS_PER_FP * 64 + 2;

#[derive(Debug, Clone)]
pub struct PopcountBaldiIndex<const N: usize> {
    offsets: Vec<u32>,
    words: Vec<[u64; N]>,
    orig_indices: Vec<u32>,
}

impl<const N: usize> PopcountBaldiIndex<N> {
    pub fn build(records: &[([u64; N], u32)]) -> Self {
        let max_bits = N * 64;
        let num_buckets = max_bits + 1;
        let mut counts = vec![0u32; num_buckets + 1];
        for &(_, pop) in records {
            let p = (pop as usize).min(max_bits);
            counts[p + 1] += 1;
        }
        for i in 1..counts.len() {
            counts[i] += counts[i - 1];
        }
        let mut write_pos = counts.clone();
        let mut words = vec![[0u64; N]; records.len()];
        let mut orig_indices = vec![0u32; records.len()];
        for (orig_idx, &(fp, pop)) in records.iter().enumerate() {
            let p = (pop as usize).min(max_bits);
            let slot = write_pos[p] as usize;
            write_pos[p] += 1;
            words[slot] = fp;
            orig_indices[slot] = orig_idx as u32;
        }
        Self {
            offsets: counts,
            words,
            orig_indices,
        }
    }

    pub fn len(&self) -> usize {
        self.words.len()
    }

    pub fn is_empty(&self) -> bool {
        self.words.is_empty()
    }

    #[inline]
    fn bucket_range(&self, pop: usize) -> (usize, usize) {
        (self.offsets[pop] as usize, self.offsets[pop + 1] as usize)
    }

    #[inline]
    fn scan_bucket_max(
        &self,
        pop: usize,
        query: &[u64; N],
        query_pop: u32,
        best_sim: &mut f64,
        best_idx: &mut usize,
    ) {
        let (start, end) = self.bucket_range(pop);
        if start == end {
            return;
        }
        let p_u32 = pop as u32;
        let max_p = query_pop.max(p_u32);
        let min_p = query_pop.min(p_u32);
        let ub = if max_p == 0 {
            0.0
        } else {
            f64::from(min_p) / f64::from(max_p)
        };
        if ub < *best_sim {
            return;
        }
        for slot in start..end {
            let sim = tanimoto_popcount_simd(query, query_pop, &self.words[slot], p_u32);
            let orig = self.orig_indices[slot] as usize;
            if sim > *best_sim || (sim == *best_sim && orig < *best_idx) {
                *best_sim = sim;
                *best_idx = orig;
            }
        }
    }

    pub fn max_tanimoto(&self, query: &[u64; N], query_pop: u32) -> (f64, usize) {
        if self.words.is_empty() {
            return (-1.0, 0);
        }
        if query_pop == 0 {
            return (0.0, 0);
        }
        let max_bits = N * 64;
        let center = (query_pop as usize).min(max_bits);
        let mut best_sim = -1.0f64;
        let mut best_idx = usize::MAX;

        self.scan_bucket_max(center, query, query_pop, &mut best_sim, &mut best_idx);

        let max_d = center.max(max_bits - center);
        for d in 1..=max_d {
            let mut hi_can = false;
            let hi = center + d;
            if hi <= max_bits {
                let ub_hi = f64::from(query_pop) / f64::from(hi as u32);
                if ub_hi >= best_sim {
                    hi_can = true;
                    self.scan_bucket_max(hi, query, query_pop, &mut best_sim, &mut best_idx);
                }
            }

            let mut lo_can = false;
            if d <= center {
                let lo = center - d;
                let ub_lo = f64::from(lo as u32) / f64::from(query_pop);
                if ub_lo >= best_sim {
                    lo_can = true;
                    self.scan_bucket_max(lo, query, query_pop, &mut best_sim, &mut best_idx);
                }
            }

            if !hi_can && !lo_can {
                break;
            }
        }

        (best_sim, best_idx)
    }

    pub fn search_threshold(
        &self,
        query: &[u64; N],
        query_pop: u32,
        min_tanimoto: f64,
    ) -> Vec<(usize, f64)> {
        if self.words.is_empty() || min_tanimoto > 1.0 {
            return Vec::new();
        }
        let min_t = min_tanimoto.max(0.0);
        if min_t == 0.0 {
            let mut all = Vec::with_capacity(self.words.len());
            for (slot, &orig) in self.orig_indices.iter().enumerate() {
                let pop_b = popcount_slice_words(&self.words[slot]);
                let sim = tanimoto_popcount_simd(query, query_pop, &self.words[slot], pop_b);
                all.push((orig as usize, sim));
            }
            all.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            return all;
        }
        if query_pop == 0 {
            return Vec::new();
        }
        let max_bits = N * 64;
        let qf = f64::from(query_pop);
        let p_min = ((min_t * qf).ceil() as usize).clamp(1, max_bits);
        let p_max = ((qf / min_t).floor() as usize).min(max_bits);
        if p_min > p_max {
            return Vec::new();
        }

        let mut hits = Vec::new();
        for p in p_min..=p_max {
            let (start, end) = self.bucket_range(p);
            if start == end {
                continue;
            }
            let p_u32 = p as u32;
            let min_inter = ((min_t * f64::from(query_pop + p_u32)) / (1.0 + min_t)).ceil() as u32;
            for slot in start..end {
                let inter = intersect_popcount_words(query, &self.words[slot]);
                if inter < min_inter {
                    continue;
                }
                let union = query_pop + p_u32 - inter;
                let sim = f64::from(inter) / f64::from(union);
                if sim >= min_t {
                    hits.push((self.orig_indices[slot] as usize, sim));
                }
            }
        }
        hits.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        hits
    }

    pub fn batch_search_threshold(
        &self,
        queries: &[([u64; N], u32)],
        min_tanimoto: f64,
    ) -> Vec<Vec<(usize, f64)>> {
        queries
            .par_iter()
            .map(|(q, q_pop)| self.search_threshold(q, *q_pop, min_tanimoto))
            .collect()
    }
}

#[inline]
fn popcount_slice_words<const N: usize>(words: &[u64; N]) -> u32 {
    let mut sum = 0u32;
    for &w in words {
        sum += w.count_ones();
    }
    sum
}

#[inline]
fn intersect_popcount_words<const N: usize>(a: &[u64; N], b: &[u64; N]) -> u32 {
    let mut lanes = [0u32; 4];
    let (a_chunks, a_rem) = a.as_chunks::<4>();
    let (b_chunks, b_rem) = b.as_chunks::<4>();
    for (ca, cb) in a_chunks.iter().zip(b_chunks.iter()) {
        for lane in 0..4 {
            lanes[lane] += (ca[lane] & cb[lane]).count_ones();
        }
    }
    let mut rem_sum = 0u32;
    for (&xa, &xb) in a_rem.iter().zip(b_rem.iter()) {
        rem_sum += (xa & xb).count_ones();
    }
    lanes.iter().sum::<u32>() + rem_sum
}

#[inline]
fn align_up_64(n: usize) -> usize {
    (n + 63) & !63
}

#[inline]
fn read_le_u32(slice: &[u8], idx: usize) -> u32 {
    let off = idx * 4;
    u32::from_le_bytes(slice[off..off + 4].try_into().unwrap())
}

#[inline]
fn read_le_u64_at(slice: &[u8], byte_off: usize) -> u64 {
    u64::from_le_bytes(slice[byte_off..byte_off + 8].try_into().unwrap())
}

#[inline]
fn intersect_popcount_le_bytes(query: &[u64; 32], fp_bytes: &[u8]) -> u32 {
    let mut lanes = [0u32; 4];
    for chunk_idx in 0..8 {
        let q_base = chunk_idx * 4;
        let b_base = chunk_idx * 32;
        lanes[0] += (query[q_base] & read_le_u64_at(fp_bytes, b_base)).count_ones();
        lanes[1] += (query[q_base + 1] & read_le_u64_at(fp_bytes, b_base + 8)).count_ones();
        lanes[2] += (query[q_base + 2] & read_le_u64_at(fp_bytes, b_base + 16)).count_ones();
        lanes[3] += (query[q_base + 3] & read_le_u64_at(fp_bytes, b_base + 24)).count_ones();
    }
    lanes[0] + lanes[1] + lanes[2] + lanes[3]
}

#[derive(Debug)]
pub struct MmapFpStore2048 {
    mmap: Mmap,
    record_count: usize,
    offsets_off: usize,
    orig_off: usize,
    words_off: usize,
    payload_blake3: String,
}

impl MmapFpStore2048 {
    pub fn write_from_fps(path: &Path, fps: &[([u64; 32], u32)]) -> Result<String> {
        let idx = PopcountBaldiIndex::<32>::build(fps);
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent)?;
        }

        let record_count = idx.len();
        let offsets_bytes_len = CNFP_OFFSETS_COUNT * 4;
        let orig_bytes_len = record_count * 4;
        let words_bytes_len = record_count * CNFP_FP_BYTES;

        let offsets_off = CNFP_HEADER_LEN;
        let orig_off = align_up_64(offsets_off + offsets_bytes_len);
        let words_off = align_up_64(orig_off + orig_bytes_len);
        let total_len = words_off + words_bytes_len;

        let mut payload = vec![0u8; total_len - CNFP_HEADER_LEN];
        for (i, &v) in idx.offsets.iter().enumerate() {
            let pos = i * 4;
            payload[pos..pos + 4].copy_from_slice(&v.to_le_bytes());
        }
        let rel_orig_off = orig_off - CNFP_HEADER_LEN;
        for (i, &v) in idx.orig_indices.iter().enumerate() {
            let pos = rel_orig_off + i * 4;
            payload[pos..pos + 4].copy_from_slice(&v.to_le_bytes());
        }
        let rel_words_off = words_off - CNFP_HEADER_LEN;
        for (i, fp) in idx.words.iter().enumerate() {
            let fp_base = rel_words_off + i * CNFP_FP_BYTES;
            for (w_idx, &word) in fp.iter().enumerate() {
                let w_pos = fp_base + w_idx * 8;
                payload[w_pos..w_pos + 8].copy_from_slice(&word.to_le_bytes());
            }
        }

        let hash = blake3::hash(&payload);
        let mut header = [0u8; CNFP_HEADER_LEN];
        header[0..8].copy_from_slice(CNFP_MAGIC);
        header[8..12].copy_from_slice(&CNFP_VERSION.to_le_bytes());
        header[12..16].copy_from_slice(&(CNFP_WORDS_PER_FP as u32).to_le_bytes());
        header[16..24].copy_from_slice(&(record_count as u64).to_le_bytes());
        header[24..32].copy_from_slice(&(offsets_off as u64).to_le_bytes());
        header[32..40].copy_from_slice(&(orig_off as u64).to_le_bytes());
        header[40..48].copy_from_slice(&(words_off as u64).to_le_bytes());
        header[48..80].copy_from_slice(hash.as_bytes());

        let tmp_path = path.with_extension("cnfp.tmp");
        {
            let mut file = File::create(&tmp_path)
                .with_context(|| format!("creating mmap fp store {}", tmp_path.display()))?;
            file.write_all(&header)?;
            file.write_all(&payload)?;
            file.sync_all()?;
        }
        fs::rename(&tmp_path, path)
            .with_context(|| format!("moving mmap fp store into {}", path.display()))?;

        Ok(hash.to_hex().to_string())
    }

    pub fn open(path: &Path, verify_checksum: bool) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("opening mmap fp store {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file) }
            .with_context(|| format!("memory-mapping {}", path.display()))?;
        if mmap.len() < CNFP_HEADER_LEN + CNFP_OFFSETS_COUNT * 4 {
            bail!("{} is too small to be a valid CNFP2048 store", path.display());
        }
        if &mmap[0..8] != CNFP_MAGIC {
            bail!("invalid CNFP magic in {}", path.display());
        }
        let version = u32::from_le_bytes(mmap[8..12].try_into().unwrap());
        if version != CNFP_VERSION {
            bail!("unsupported CNFP version {version} in {}", path.display());
        }
        let words_per_fp = u32::from_le_bytes(mmap[12..16].try_into().unwrap()) as usize;
        if words_per_fp != CNFP_WORDS_PER_FP {
            bail!(
                "unsupported words_per_fp {words_per_fp} (expected {CNFP_WORDS_PER_FP})"
            );
        }
        let record_count = u64::from_le_bytes(mmap[16..24].try_into().unwrap()) as usize;
        let offsets_off = u64::from_le_bytes(mmap[24..32].try_into().unwrap()) as usize;
        let orig_off = u64::from_le_bytes(mmap[32..40].try_into().unwrap()) as usize;
        let words_off = u64::from_le_bytes(mmap[40..48].try_into().unwrap()) as usize;
        if offsets_off != CNFP_HEADER_LEN
            || orig_off < offsets_off + CNFP_OFFSETS_COUNT * 4
            || words_off < orig_off + record_count * 4
        {
            bail!("invalid CNFP section offsets in {}", path.display());
        }
        let expected_len = words_off + record_count * CNFP_FP_BYTES;
        if mmap.len() != expected_len {
            bail!(
                "CNFP file length {} != expected {} in {}",
                mmap.len(),
                expected_len,
                path.display()
            );
        }

        let offsets_slice = &mmap[offsets_off..offsets_off + CNFP_OFFSETS_COUNT * 4];
        let mut prev = 0u32;
        for i in 0..CNFP_OFFSETS_COUNT {
            let cur = read_le_u32(offsets_slice, i);
            if cur < prev {
                bail!("non-monotonic bucket offsets in {}", path.display());
            }
            prev = cur;
        }
        if prev as usize != record_count {
            bail!(
                "CNFP terminal bucket offset {} != record_count {}",
                prev,
                record_count
            );
        }

        let expected_blake = &mmap[48..80];
        if verify_checksum {
            let actual = blake3::hash(&mmap[CNFP_HEADER_LEN..expected_len]);
            if actual.as_bytes() != expected_blake {
                bail!(
                    "CNFP BLAKE3 checksum mismatch in {}",
                    path.display()
                );
            }
        }

        let payload_blake3 = hex::encode(expected_blake);
        Ok(Self {
            mmap,
            record_count,
            offsets_off,
            orig_off,
            words_off,
            payload_blake3,
        })
    }

    pub fn len(&self) -> usize {
        self.record_count
    }

    pub fn is_empty(&self) -> bool {
        self.record_count == 0
    }

    pub fn payload_blake3(&self) -> &str {
        &self.payload_blake3
    }

    #[inline]
    fn offsets_slice(&self) -> &[u8] {
        &self.mmap[self.offsets_off..self.offsets_off + CNFP_OFFSETS_COUNT * 4]
    }

    #[inline]
    fn orig_slice(&self) -> &[u8] {
        &self.mmap[self.orig_off..self.orig_off + self.record_count * 4]
    }

    #[inline]
    fn words_slice(&self) -> &[u8] {
        &self.mmap[self.words_off..self.words_off + self.record_count * CNFP_FP_BYTES]
    }

    #[inline]
    fn bucket_range(&self, pop: usize) -> (usize, usize) {
        let off = self.offsets_slice();
        (read_le_u32(off, pop) as usize, read_le_u32(off, pop + 1) as usize)
    }

    #[inline]
    fn scan_bucket_max(
        &self,
        pop: usize,
        query: &[u64; 32],
        query_pop: u32,
        best_sim: &mut f64,
        best_idx: &mut usize,
    ) {
        let (start, end) = self.bucket_range(pop);
        if start == end {
            return;
        }
        let p_u32 = pop as u32;
        let max_p = query_pop.max(p_u32);
        let min_p = query_pop.min(p_u32);
        let ub = if max_p == 0 {
            0.0
        } else {
            f64::from(min_p) / f64::from(max_p)
        };
        if ub < *best_sim {
            return;
        }
        let orig_bytes = self.orig_slice();
        let word_bytes = self.words_slice();
        for slot in start..end {
            let fp_bytes = &word_bytes[slot * CNFP_FP_BYTES..(slot + 1) * CNFP_FP_BYTES];
            let inter = intersect_popcount_le_bytes(query, fp_bytes);
            let union = query_pop + p_u32 - inter;
            let sim = if union == 0 {
                0.0
            } else {
                f64::from(inter) / f64::from(union)
            };
            let orig = read_le_u32(orig_bytes, slot) as usize;
            if sim > *best_sim || (sim == *best_sim && orig < *best_idx) {
                *best_sim = sim;
                *best_idx = orig;
            }
        }
    }

    pub fn max_tanimoto(&self, query: &[u64; 32], query_pop: u32) -> (f64, usize) {
        if self.record_count == 0 {
            return (-1.0, 0);
        }
        if query_pop == 0 {
            return (0.0, 0);
        }
        let max_bits = CNFP_WORDS_PER_FP * 64;
        let center = (query_pop as usize).min(max_bits);
        let mut best_sim = -1.0f64;
        let mut best_idx = usize::MAX;

        self.scan_bucket_max(center, query, query_pop, &mut best_sim, &mut best_idx);

        let max_d = center.max(max_bits - center);
        for d in 1..=max_d {
            let mut hi_can = false;
            let hi = center + d;
            if hi <= max_bits {
                let ub_hi = f64::from(query_pop) / f64::from(hi as u32);
                if ub_hi >= best_sim {
                    hi_can = true;
                    self.scan_bucket_max(hi, query, query_pop, &mut best_sim, &mut best_idx);
                }
            }

            let mut lo_can = false;
            if d <= center {
                let lo = center - d;
                let ub_lo = f64::from(lo as u32) / f64::from(query_pop);
                if ub_lo >= best_sim {
                    lo_can = true;
                    self.scan_bucket_max(lo, query, query_pop, &mut best_sim, &mut best_idx);
                }
            }

            if !hi_can && !lo_can {
                break;
            }
        }

        (best_sim, best_idx)
    }

    pub fn search_threshold(
        &self,
        query: &[u64; 32],
        query_pop: u32,
        min_tanimoto: f64,
    ) -> Vec<(usize, f64)> {
        if self.record_count == 0 || min_tanimoto > 1.0 {
            return Vec::new();
        }
        let min_t = min_tanimoto.max(0.0);
        let max_bits = CNFP_WORDS_PER_FP * 64;
        let orig_bytes = self.orig_slice();
        let word_bytes = self.words_slice();

        if min_t == 0.0 {
            let mut all = Vec::with_capacity(self.record_count);
            for p in 0..=max_bits {
                let (start, end) = self.bucket_range(p);
                let p_u32 = p as u32;
                for slot in start..end {
                    let fp_bytes = &word_bytes[slot * CNFP_FP_BYTES..(slot + 1) * CNFP_FP_BYTES];
                    let inter = intersect_popcount_le_bytes(query, fp_bytes);
                    let union = query_pop + p_u32 - inter;
                    let sim = if union == 0 {
                        0.0
                    } else {
                        f64::from(inter) / f64::from(union)
                    };
                    all.push((read_le_u32(orig_bytes, slot) as usize, sim));
                }
            }
            all.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            return all;
        }

        if query_pop == 0 {
            return Vec::new();
        }
        let qf = f64::from(query_pop);
        let p_min = ((min_t * qf).ceil() as usize).clamp(1, max_bits);
        let p_max = ((qf / min_t).floor() as usize).min(max_bits);
        if p_min > p_max {
            return Vec::new();
        }

        let mut hits = Vec::new();
        for p in p_min..=p_max {
            let (start, end) = self.bucket_range(p);
            if start == end {
                continue;
            }
            let p_u32 = p as u32;
            let min_inter = ((min_t * f64::from(query_pop + p_u32)) / (1.0 + min_t)).ceil() as u32;
            for slot in start..end {
                let fp_bytes = &word_bytes[slot * CNFP_FP_BYTES..(slot + 1) * CNFP_FP_BYTES];
                let inter = intersect_popcount_le_bytes(query, fp_bytes);
                if inter < min_inter {
                    continue;
                }
                let union = query_pop + p_u32 - inter;
                let sim = f64::from(inter) / f64::from(union);
                if sim >= min_t {
                    hits.push((read_le_u32(orig_bytes, slot) as usize, sim));
                }
            }
        }
        hits.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        hits
    }

    pub fn batch_search_threshold(
        &self,
        queries: &[([u64; 32], u32)],
        min_tanimoto: f64,
    ) -> Vec<Vec<(usize, f64)>> {
        queries
            .par_iter()
            .map(|(q, q_pop)| self.search_threshold(q, *q_pop, min_tanimoto))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::screening::{max_tanimoto_pruned, popcount_words, tanimoto_scalar};
    use std::io::{Read as _, Seek as _, SeekFrom};

    fn lcg_next(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state
    }

    fn synth_fps(seed: u64, n: usize) -> Vec<([u64; 32], u32)> {
        let mut s = seed;
        let mut out = Vec::with_capacity(n + 4);
        out.push(([0u64; 32], 0));
        for i in 0..n {
            let mut w = [0u64; 32];
            let k = if i % 7 == 0 { 0 } else { ((i * 17) % 120) + 8 };
            for _ in 0..k {
                let b = (lcg_next(&mut s) >> 32) as usize % 2048;
                w[b / 64] |= 1u64 << (b % 64);
            }
            let pop = popcount_words(&w);
            out.push((w, pop));
        }
        let dup = out[5];
        out.push(dup);
        out.push(([0u64; 32], 0));
        out
    }

    #[test]
    fn popcount_index_and_mmap_match_bruteforce_bit_exact() {
        let targets = synth_fps(4242, 400);
        let mut queries = synth_fps(9191, 80);
        queries.push(targets[5]);
        queries.push(targets[17]);

        let index = PopcountBaldiIndex::<32>::build(&targets);
        let tmp = tempfile::tempdir().unwrap();
        let cnfp_path = tmp.path().join("targets.cnfp");
        let digest = MmapFpStore2048::write_from_fps(&cnfp_path, &targets).unwrap();
        let store = MmapFpStore2048::open(&cnfp_path, true).unwrap();
        assert_eq!(store.payload_blake3(), digest);
        assert_eq!(store.len(), targets.len());

        for (q, q_pop) in &queries {
            let mut brute_sim = -1.0f64;
            let mut brute_idx = 0usize;
            for (idx, (t, _)) in targets.iter().enumerate() {
                let s = tanimoto_scalar(q, t);
                if s > brute_sim {
                    brute_sim = s;
                    brute_idx = idx;
                }
            }
            let pruned = max_tanimoto_pruned(q, *q_pop, &targets);
            let indexed = index.max_tanimoto(q, *q_pop);
            let mapped = store.max_tanimoto(q, *q_pop);
            assert_eq!(pruned, (brute_sim, brute_idx));
            assert_eq!(indexed, (brute_sim, brute_idx));
            assert_eq!(mapped, (brute_sim, brute_idx));
        }
    }

    #[test]
    fn search_threshold_matches_bruteforce_across_cutoffs() {
        let mut targets = synth_fps(1337, 300);
        let q = targets[11];
        let mut near = q.0;
        near[0] ^= 0x3;
        let near_pop = popcount_words(&near);
        targets.push((near, near_pop));

        let index = PopcountBaldiIndex::<32>::build(&targets);
        let tmp = tempfile::tempdir().unwrap();
        let cnfp_path = tmp.path().join("thresh.cnfp");
        MmapFpStore2048::write_from_fps(&cnfp_path, &targets).unwrap();
        let store = MmapFpStore2048::open(&cnfp_path, true).unwrap();

        let queries = vec![q, targets[0], targets[29]];
        for cutoff in [0.0, 0.2, 0.5, 0.7, 0.95, 1.0] {
            let batch_idx = index.batch_search_threshold(&queries, cutoff);
            let batch_mmap = store.batch_search_threshold(&queries, cutoff);
            for (qi, (q_w, _)) in queries.iter().enumerate() {
                let mut expected = Vec::new();
                for (ti, (t_w, _)) in targets.iter().enumerate() {
                    let s = tanimoto_scalar(q_w, t_w);
                    if s >= cutoff {
                        expected.push((ti, s));
                    }
                }
                expected.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                assert_eq!(batch_idx[qi], expected, "cutoff={cutoff} qi={qi}");
                assert_eq!(batch_mmap[qi], expected, "mmap cutoff={cutoff} qi={qi}");
            }
        }
    }

    #[test]
    fn mmap_store_detects_blake3_corruption() {
        let targets = synth_fps(555, 10);
        let tmp = tempfile::tempdir().unwrap();
        let cnfp_path = tmp.path().join("corrupt.cnfp");
        MmapFpStore2048::write_from_fps(&cnfp_path, &targets).unwrap();

        {
            let mut file = fs::OpenOptions::new()
                .read(true)
                .write(true)
                .open(&cnfp_path)
                .unwrap();
            file.seek(SeekFrom::End(-8)).unwrap();
            let mut b = [0u8; 1];
            file.read_exact(&mut b).unwrap();
            b[0] ^= 0xff;
            file.seek(SeekFrom::End(-8)).unwrap();
            file.write_all(&b).unwrap();
        }

        let err = MmapFpStore2048::open(&cnfp_path, true).unwrap_err();
        assert!(err.to_string().contains("BLAKE3 checksum mismatch"));
    }
}
