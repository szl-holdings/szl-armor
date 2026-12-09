# LEADERS-STUDY: szl-armor (tranche t10, 2026-12-09)

Status: PROPOSE-ONLY research card. This file is a study proposal, not an approved plan and not an implementation. Nothing here authorizes any change to this repository. Merge or close is an owner decision. Scope: public-surface study (GitHub + published standards). Detection rule: every technique carries a source + an applicability test. Unverifiable claims are marked unverified and are not adopted.

## Repository under study (measured 2026-12-09)

szl-armor: Duplex-safe DNA archive codec for the SZL governed-AI estate. Self-labels (verbatim, requester-supplied from the README): "Duplex-safe DNA archive codec - estate clean-room study artifact. Zero RNG. Zero fitted parameters. Zero external dependencies. Pure Python 3." and "the product of an independent deep study of, and clean-room reimplementation inspired by, the public MIT work 'Klein V4 Symmetry on the Double-Stranded Codon Torus: Self-Clocking Error-Correcting DNA Archives...' by Victor Logvinovich and Jean-Claude Perez. We adopted their engineering constraint set (CpG=0, APOBEC3=0, MaxRun<=2 both strands; Golay[23,12,7]) and their zero-RNG / exact-proof ethos. We did not run their 56-proof suite; their CI badge is not independently verified here." No docs/ existed at qualification time (fresh raw root listing 2026-12-09: .github, LICENSE, NOTICE.md, README.md, receipts, szl_armor.py); no study of any name existed; 0 open PRs (raw: {"result":[]}).

## Domain leaders (DNA storage / error-correcting codes)

Honest gap: no DNA-storage leader exists in the estate round packs (rounds 2-7); both leaders below are OUTSIDE-PACK SOURCES, flagged per doctrine.
L1. Goldman et al. 2013, DNA fountain-code storage (OUTSIDE-PACK SOURCE: Nature Biotechnology 31, 644-646, published literature). Absorb candidate: fountain-style adaptive redundancy allocation as an alternative to fixed Golay[23,12,7] block redundancy. Test: retrieval at equal logical density with fewer redundant fragments; self-test battery extended with a fountain-vs-Golay comparison, zero-RNG preserved.
L2. Church/Gao/Kosuri 2012 next-gen DNA storage (OUTSIDE-PACK SOURCE: Science 337, 1628, published literature). Absorb candidate: duplex-safety constraint accounting that reports per-strand homopolymer run distributions in receipts, not just pass/fail. Test: a receipt prints MaxRun and CpG/APOBEC3 counts for both strands of every encoded block.
W1. (watch only, applicability test unrunnable from this surface) Klein V4 upstream 56-proof suite: the repo self-labels it not independently verified; running external proofs is owner-gated external contact. Watch item, not adopted.

## UNAPPROVED absorb candidates (none approved by this card)

A1. Fountain-vs-Golay redundancy comparison pilot. A2. Per-strand constraint-distribution receipts. A3. (watch) upstream Klein V4 proof-suite verification, owner-gated.

## Honest gaps

Upstream Klein V4 evolution past the studied snapshot is unobserved; their CI badge is unverified here (repo self-label). Biological-synthesis viability is out of scope: this codec's duplex-safety is an information-theoretic constraint set, not a wet-lab claim. Energy/carbon: UNAVAILABLE (not measured). This study is UNSIGNED and is not an authorization artifact, not a merge approval. Observations are same-day and can drift; re-verify before any use.

## Doctrine preserves

Fail-closed stays the default. MEASURED-only claims. NO_RANKING. Zero-RNG / exact-proof ethos is a correctness property, never a performance claim. Research pilot only; this card creates no obligation and no deadline.
