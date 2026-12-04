//! sralign: streaming SRA/ENA short-read aligner (minimap2-style minimizer seeding and
//! chaining, banded affine-gap extension) with optional CUDA acceleration of the extension step.

pub mod align;
pub mod alphabet;
pub mod bam;
pub mod dp;
pub mod fasta;
pub mod fastq;
pub mod gpu;
pub mod index;
pub mod minimizer;
pub mod pipeline;
pub mod scoring;
pub mod source;

#[cfg(feature = "python")]
mod python;
