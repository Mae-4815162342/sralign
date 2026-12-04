//! Scoring scheme and presets, mirroring bowtie2 defaults.

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FuncKind {
    Const,
    Linear,
    Sqrt,
    Log,
}

/// bowtie2-style function `f(x) = a + b * g(x)` (e.g. `L,-0.6,-0.6`).
#[derive(Clone, Copy, Debug)]
pub struct Func {
    pub kind: FuncKind,
    pub a: f64,
    pub b: f64,
}

impl Func {
    pub fn parse(s: &str) -> Result<Func, String> {
        let p: Vec<&str> = s.split(',').collect();
        if p.len() != 3 {
            return Err(format!("bad function '{s}', expected e.g. L,-0.6,-0.6"));
        }
        let kind = match p[0] {
            "C" => FuncKind::Const,
            "L" => FuncKind::Linear,
            "S" => FuncKind::Sqrt,
            "G" => FuncKind::Log,
            _ => return Err(format!("bad function type in '{s}'")),
        };
        let a = p[1].parse::<f64>().map_err(|e| e.to_string())?;
        let b = p[2].parse::<f64>().map_err(|e| e.to_string())?;
        Ok(Func { kind, a, b })
    }
    pub fn eval(&self, x: f64) -> f64 {
        match self.kind {
            FuncKind::Const => self.a,
            FuncKind::Linear => self.a + self.b * x,
            FuncKind::Sqrt => self.a + self.b * x.sqrt(),
            FuncKind::Log => self.a + self.b * x.ln(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Scoring {
    pub local: bool,
    /// match bonus (0 in end-to-end mode, 2 in local mode)
    pub ma: i32,
    pub mp_max: i32,
    pub mp_min: i32,
    pub np: i32,
    pub rdg_open: i32,
    pub rdg_ext: i32,
    pub rfg_open: i32,
    pub rfg_ext: i32,
    /// no gaps within this many positions of either read end
    pub gbar: i32,
    pub score_min: Func,
    /// mismatch penalty indexed by phred quality (0..=63)
    pub mm_table: [i32; 64],
}

impl Scoring {
    pub fn new(local: bool) -> Scoring {
        let mut s = Scoring {
            local,
            ma: if local { 2 } else { 0 },
            mp_max: 6,
            mp_min: 2,
            np: 1,
            rdg_open: 5,
            rdg_ext: 3,
            rfg_open: 5,
            rfg_ext: 3,
            gbar: 4,
            score_min: if local {
                Func { kind: FuncKind::Log, a: 20.0, b: 8.0 }
            } else {
                Func { kind: FuncKind::Linear, a: -0.6, b: -0.6 }
            },
            mm_table: [0; 64],
        };
        s.rebuild();
        s
    }

    /// Recompute derived tables after changing penalties.
    pub fn rebuild(&mut self) {
        for q in 0..64 {
            let qf = (q.min(40)) as f64 / 40.0;
            self.mm_table[q] = self.mp_min + ((self.mp_max - self.mp_min) as f64 * qf).floor() as i32;
        }
    }

    #[inline(always)]
    pub fn mm_pen(&self, q: u8) -> i32 {
        self.mm_table[(q.min(63)) as usize]
    }

    /// Minimum valid alignment score for a read of length `len` (truncated toward 0 like bowtie2).
    pub fn min_score(&self, len: usize) -> i32 {
        let v = self.score_min.eval(len as f64);
        let v = v.trunc() as i32;
        if self.local {
            v.max(1)
        } else {
            v.min(self.perfect(len))
        }
    }

    pub fn perfect(&self, len: usize) -> i32 {
        self.ma * len as i32
    }

    /// Maximum number of gap positions that can still yield a valid alignment:
    /// this is the half-width of the DP band.
    pub fn max_gaps(&self, len: usize, cap: usize) -> usize {
        let budget = self.perfect(len) - self.min_score(len);
        let open = self.rdg_open.min(self.rfg_open);
        let ext = self.rdg_ext.min(self.rfg_ext).max(1);
        let g = if budget <= open { 0 } else { ((budget - open) / ext) as usize };
        g.clamp(1, cap)
    }
}

/// Seeding / chaining / extension effort (minimap2-style seeding, bowtie2-style `-D`).
#[derive(Clone, Debug)]
pub struct Effort {
    /// minimizers with more reference occurrences are ignored for seeding
    pub max_occ: usize,
    /// if a read only has over-represented minimizers, sample those up to this count
    pub rescue_occ: usize,
    /// chaining: max predecessors examined, max reference distance, max diagonal drift
    pub chain_h: usize,
    pub chain_max_dist: i64,
    pub chain_bw: i64,
    /// chains scoring below `chain_ratio * best` (or `min_chain_score`) are not extended
    pub chain_ratio: f32,
    pub min_chain_score: f32,
    /// consecutive extensions that improve neither best nor second-best before stopping
    pub max_fail: usize,
    /// maximum candidate chains extended per read
    pub max_ext: usize,
}

impl Effort {
    pub fn preset(name: &str, _local: bool) -> Result<Effort, String> {
        let (d, ext, occ, ratio) = match name {
            "very-fast" => (5, 8, 200, 0.5),
            "fast" => (10, 15, 500, 0.4),
            "sensitive" => (15, 25, 1000, 0.3),
            "very-sensitive" => (20, 40, 2000, 0.2),
            _ => return Err(format!("unknown preset '{name}'")),
        };
        Ok(Effort {
            max_occ: occ,
            rescue_occ: 20000,
            chain_h: 50,
            chain_max_dist: 2000,
            chain_bw: 100,
            chain_ratio: ratio,
            min_chain_score: 0.0,
            max_fail: d,
            max_ext: ext,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn defaults() {
        let s = Scoring::new(false);
        assert_eq!(s.min_score(100), -60);
        assert_eq!(s.mm_pen(40), 6);
        assert_eq!(s.mm_pen(0), 2);
        assert_eq!(s.mm_pen(20), 4);
        let l = Scoring::new(true);
        assert_eq!(l.min_score(100), 56);
        let e = Effort::preset("sensitive", false).unwrap();
        assert_eq!(e.max_fail, 15);
    }
}
