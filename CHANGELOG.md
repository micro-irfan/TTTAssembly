# Changelog

All notable changes to this project are documented in this file.

## [1.1.0] - Unreleased

- Added a standalone assembly-QC workflow (`assembly_qc.nf`, conda-only for now): gfastats,
  seqtk telo, compleasm, QUAST, Merqury, Merfin. Independent of the main pipeline — takes
  assembly FASTA(s) directly
- assembly-QC: added `blobtools` to `--tools`, which builds a BlobToolKit snail plot per
  assembly from compleasm's BUSCO-format table (requires `compleasm`).
- assembly-QC: lowered compleasm cpus to 12 and QUAST to 16 (from 48), so per-assembly
  compleasm runs can overlap instead of running one at a time.

## [1.0.0] - 2026-08-21

- Initial Commit: Established Expert Workflow (Dorado Correct + Verkko for ULK + Pore-C) 
  added based on ONT's recommendations