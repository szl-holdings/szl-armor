# szl-armor

**Duplex-safe DNA archive codec — estate clean-room study artifact.**
Zero RNG. Zero fitted parameters. Zero external dependencies. Pure Python 3.

```bash
python3 szl_armor.py --self-test   # 13/13 PASS, seals receipts/szl_armor_v*_selftest_receipt.json
python3 szl_armor.py --demo        # FASTA + forensic telemetry
```

## Scope and data boundary

SARS-CoV-2 forensic-genomics claims are out of scope and are neither reproduced nor endorsed. Non-clinical status, acceptance of patient data or PHI, and synthetic-only status are UNKNOWN.

## Lineage and attribution

This repository is the product of an independent deep study of, and clean-room
reimplementation inspired by, the public MIT work **"Klein V4 Symmetry on the
Double-Stranded Codon Torus: Self-Clocking Error-Correcting DNA Archives..."**
by **Victor Logvinovich** and **Jean-Claude Perez**
([source repo](https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics),
[Zenodo 24833761](https://zenodo.org/records/24833761),
[studio v2.3](https://dr-logvinovich.github.io/klein-v4-dna-archive-and-forensics/klein_v4_torus_theorem_studio_v2_3.html)).
See NOTICE.md. Scope honesty:

- We adopted their **engineering constraint set** (below) and their zero-RNG /
  exact-proof ethos, which aligns with this estate's receipt doctrine.
- We did **not** run their 56-proof suite; their CI badge is not independently
  verified here.
- Their **SARS-CoV-2 forensic-genomics claims are out of scope**: neither
  reproduced nor endorsed.

## What it does

```
payload -> CRC-32 frame -> 12-bit words -> Golay[23,12,7] codewords
        -> constraint-valid DNA walk (exact-integer unranking)
```

Two modes:

- **archive**: one monolithic constraint-valid walk (densest; single oligo).
- **armor**: block pool — each 23-bit codeword is its own oligo-sized walk;
  standard DNA-storage pool model; per-oligo duplex safety.

## The duplex-safe constraint set

Enforced on **both Watson and Crick strands** by reverse-complement closure
(a motif set closed under RC gives both-strand guarantees from a one-strand
walk — proved by `P3`):

- **CpG = 0**: `CG` and `GC` banned on the Watson walk (Watson `CG` is Crick `GC`).
- **APOBEC3 context = 0**: `TCW` plus reverse complements: `TCA`, `TCT`, `AGA`, `TGA`.
- **MaxRun <= 2**: any triple `XXX` banned.

## Our math deltas (what is estate-native here)

- **Combinatorial index addressing**: the archive is an integer; the sequence is
  its address in the exact enumeration of constraint-valid walks. Walk counts
  are exact integers (arbitrary precision); capacity accounting is exact, not
  estimated.
- **Klein four-group kernel**: nucleotides as 2-bit `(ry, sw)` vectors;
  `V4 = {I, T, R, S}` acts by XOR masks — mask `T` is the transition operator
  (A<->G, T<->C), mask `R` is the Watson-Crick complement, mask `S` the
  transversion swap. Group closure and mask semantics are machine-checked (`P1`, `P2`).
- **Golay[23,12,7] exact decoder**: the 2048 weight-<=3 coset leaders map
  bijectively onto all syndromes (perfect code) — built and checked at runtime (`P5`, `P6`).
- **13 zero-RNG machine-checked proofs**; every run seals a sha256 receipt.

Measured on the 93-byte demo payload: constrained-layer capacity ~1.53 bits/nt
(23 codeword bits per 15-nt block); mode archive total 958 nt; mode armor
64 blocks x 15 nt. Constraint telemetry (`cpg_watson/crick = 0`,
`apobec3_watson/crick = 0`, `maxrun <= 2` on both strands) is asserted at
encode time and re-verified independently in the proof suite.

## Honest limits (no manufactured green)

- **Substitutions are DETECTED, not corrected** (loud walk/syndrome/CRC
  failure). The source project's Viterbi C1d construction is more
  substitution-tolerant than index addressing; that tradeoff is documented, not
  hidden. In-sequence substitution correction is future work.
- **Indels** are out of scope; they break framing and fail loudly.
- **PR2 parity** is reported as telemetry, not enforced.
- Golay protection applies to the **bit domain** (per codeword), which is the
  domain a synthesis/read layer reports; it does not localize sequence
  substitutions in this architecture.

## Field context (leaders this study was read against)

Church et al. 2012 (one bit per base); Goldman et al., Nature 2013
(alternating-code constraints); Grass et al. (Reed-Solomon); Blawat et al. 2016;
Erlich & Zielinski, **DNA Fountain**, Science 2017 (1.98 bits/nt, fountain
codes); Press, Hawkins, Jones & Schiffer, **HEDGES**, Science 2020 (robust
statistical decoding); IEEE OJCOMS 2026 survey; BMC Bioinformatics 2024
variable-to-variable length coding. The constraint set used here (CpG,
APOBEC3 context, homopolymer runs, duplex safety) follows the same
biochemical-error-model reasoning that underpins that literature, sharpened by
the source project's duplex (both-strand) formulation.

## What this is NOT

- It is not a substitution corrector: substitutions are detected through loud walk, syndrome, or CRC failure, and in-sequence substitution correction is future work.
- It does not handle indels: indels are out of scope, break framing, and fail loudly.
- It does not enforce PR2 parity; PR2 parity is reported as telemetry only.
- Its Golay protection is limited to the bit domain per codeword and does not localize sequence substitutions in this architecture.
- It does not independently verify the source project's 56-proof suite or CI badge; the suite was not run here.

## License

MIT (see LICENSE). Attribution for the studied source project in NOTICE.md.
