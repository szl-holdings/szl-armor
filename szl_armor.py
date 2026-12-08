#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SZL Armor v0.1.0 — clean-room duplex-safe DNA archive codec.
Zero RNG. Zero fitted parameters. Zero external dependencies.

Lineage: independent estate study of the public MIT work "Klein V4 Symmetry
on the Double-Stranded Codon Torus" by V. Logvinovich & J.-C. Perez
(https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics).
This module is a clean-room reimplementation of the *engineering constraints*
(CpG = 0, APOBEC3-motif = 0, MaxRun <= 2, enforced on BOTH Watson and Crick
strands by reverse-complement closure) using an estate-native construction:
combinatorial index addressing (exact-integer walk unranking over the
constraint automaton) plus per-codeword Golay[23,12,7] armor.

The forensic-genomics claims of the source project are out of scope here:
they are neither reproduced nor endorsed. Only codec-level properties are
claimed, and every claim below is machine-checked by --self-test with exact
integer arithmetic (no floats in proofs, no randomness anywhere).

Honest scope note: this codec models SUBSTITUTION errors only. Insertions and
deletions break block framing and are detected (loud failure), not corrected.
"""
import argparse
import datetime
import hashlib
import json
import os
import sys
import zlib
from itertools import combinations

VERSION = "0.1.0"
NTS = "ACGT"
COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}

# ---------------------------------------------------------------------------
# V4 Klein four-group kernel.
# Nucleotides as 2-bit (ry, sw) vectors: A=(0,0) G=(0,1) T=(1,0) C=(1,1).
# V4 = {I, T, R, S} acts by XOR with masks {0, 1, 2, 3}:
#   mask 1 ("T") flips the sw bit  -> A<->G, T<->C   (transitions)
#   mask 2 ("R") flips the ry bit -> A<->T, G<->C   (Watson-Crick complement)
#   mask 3 ("S") flips both       -> A<->C, G<->T   (transversions)
# ---------------------------------------------------------------------------
MASK_OF = {"I": 0, "T": 1, "R": 2, "S": 3}
NT_TO_BITS = {"A": 0b00, "G": 0b01, "T": 0b10, "C": 0b11}
BITS_TO_NT = {v: k for k, v in NT_TO_BITS.items()}


def v4_apply(element, nt):
    return BITS_TO_NT[NT_TO_BITS[nt] ^ MASK_OF[element]]


def rc(seq):
    return "".join(COMP[c] for c in reversed(seq))


# ---------------------------------------------------------------------------
# Duplex-safe constraint set (fixed a priori; zero fitted parameters).
# CpG dinucleotide banned on BOTH strands: Watson "CG" is Crick "GC", so both
# "CG" and "GC" are banned on the Watson walk.
# APOBEC3 deamination context TCW (W in {A,T}) plus its reverse complements:
# {"TCA","TCT"} u RC = {"TCA","TCT","TGA","AGA"} — banned on both strands.
# Homopolymer runs: MaxRun <= 2 => triple "XXX" banned for every base X.
# ---------------------------------------------------------------------------
BANNED_PAIRS = frozenset(["CG", "GC"])
BANNED_TRI = frozenset(["TCA", "TCT", "AGA", "TGA"])
BANNED_RUN_TRI = frozenset([b + b + b for b in NTS])


def pair_ok(ab):
    return ab not in BANNED_PAIRS


def tri_ok(abc):
    return abc not in BANNED_TRI and abc not in BANNED_RUN_TRI


STATES = [(a, b) for a in NTS for b in NTS if pair_ok(a + b)]


def successors(state):
    a, b = state
    out = []
    for c in NTS:
        if not pair_ok(b + c):
            continue
        if not tri_ok(a + b + c):
            continue
        out.append((b, c))
    return out


# ---------------------------------------------------------------------------
# Exact-integer walk counting over the constraint automaton.
# f[s][k] = number of constraint-valid walks that append k further nucleotides
# starting from state s. All values are exact Python integers; no floats.
# ---------------------------------------------------------------------------
class WalkCounter:
    def __init__(self):
        self.f = {s: [1] for s in STATES}
        self.maxk = 0

    def _extend(self, k):
        while self.maxk < k:
            self.maxk += 1
            for s in STATES:
                self.f[s].append(sum(self.f[t][self.maxk - 1] for t in successors(s)))

    def state_count(self, s, k):
        self._extend(k)
        return self.f[s][k]

    def total(self, L):
        if L < 2:
            return 0
        self._extend(L - 2)
        return sum(self.f[s][L - 2] for s in STATES)


def encode_index(N, L, wc):
    """Unrank: the N-th constraint-valid walk of length L (lexicographic by
    canonical nucleotide order A,C,G,T)."""
    tot = wc.total(L)
    if N >= tot:
        raise ValueError("index %d exceeds walk count for L=%d (%d)" % (N, L, tot))
    for s in STATES:
        c = wc.state_count(s, L - 2)
        if N < c:
            state = s
            break
        N -= c
    seq = [state[0], state[1]]
    rem = L - 2
    while rem > 0:
        for t in successors(state):
            w = wc.state_count(t, rem - 1)
            if N < w:
                state = t
                seq.append(t[1])
                rem -= 1
                break
            N -= w
        else:
            raise AssertionError("unranking invariant broken")
    return "".join(seq)


def decode_index(seq, wc):
    """Inverse of encode_index. Fails loudly if seq is not a valid walk."""
    L = len(seq)
    if L < 2 or wc.total(L) == 0:
        raise ValueError("sequence too short")
    state = (seq[0], seq[1])
    if state not in STATES:
        raise ValueError("not a valid walk (banned opening pair)")
    si = STATES.index(state)
    N = sum(wc.state_count(s, L - 2) for s in STATES[:si])
    rem = L - 2
    for c in seq[2:]:
        found = False
        for t in successors(state):
            if t[0] == state[1] and t[1] == c:
                state = t
                rem -= 1
                found = True
                break
            N += wc.state_count(t, rem - 1)
        if not found:
            raise ValueError("not a valid walk (constraint violation)")
    return N


# ---------------------------------------------------------------------------
# Golay [23,12,7] perfect binary code (exact integers only).
# Generator g(x) = x^11 + x^10 + x^6 + x^5 + x^4 + x^2 + 1  (0xC75).
# Systematic codeword: c = (m << 11) ^ ((m << 11) mod g)  -> c mod g == 0.
# Perfect-code syndrome table: the 2048 coset leaders of weight <= 3 map
# bijectively onto all 2^11 syndromes. Bounded-distance decode corrects t<=3.
# ---------------------------------------------------------------------------
GOLAY_G = 0xC75


def poly_mod(r):
    for i in range(22, 10, -1):
        if (r >> i) & 1:
            r ^= GOLAY_G << (i - 11)
    return r


def golay_encode(m12):
    return (m12 << 11) ^ poly_mod(m12 << 11)


def golay_syndrome(c23):
    return poly_mod(c23)


def _build_syndrome_table():
    table = {}
    pats = [0]
    for w in (1, 2, 3):
        for combo in combinations(range(23), w):
            pats.append(sum(1 << i for i in combo))
    for e in pats:
        s = golay_syndrome(e)
        if s in table:
            raise AssertionError("Golay syndrome collision (perfect code violated)")
        table[s] = e
    return table


_SYN_TABLE = None


def syn_table():
    global _SYN_TABLE
    if _SYN_TABLE is None:
        _SYN_TABLE = _build_syndrome_table()
    return _SYN_TABLE


def golay_decode(c23):
    """Returns (corrected_codeword, n_fixed_bits)."""
    s = golay_syndrome(c23)
    if s == 0:
        return c23, 0
    e = syn_table()[s]
    return c23 ^ e, bin(e).count("1")


# ---------------------------------------------------------------------------
# Frame: [2-byte payload length][payload][4-byte CRC-32][zero pad to /3 bytes]
# The /3 byte alignment makes the 12-bit word split exact.
# ---------------------------------------------------------------------------
def build_frame(payload):
    if len(payload) > 0xFFFF:
        raise ValueError("payload too large for v0.1 frame")
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    frame = len(payload).to_bytes(2, "big") + payload + crc.to_bytes(4, "big")
    while len(frame) % 3 != 0:
        frame += b"\x00"
    return frame


def parse_frame(frame):
    lp = int.from_bytes(frame[0:2], "big")
    end = 2 + lp
    payload = frame[2:end]
    crc = int.from_bytes(frame[end:end + 4], "big")
    if len(payload) != lp:
        raise ValueError("frame length field inconsistent")
    if zlib.crc32(payload) & 0xFFFFFFFF != crc:
        raise ValueError("CRC-32 mismatch: archive corrupted beyond Golay repair")
    if any(b != 0 for b in frame[end + 4:]):
        raise ValueError("frame padding corrupted")
    return payload


def frame_words(frame):
    nw = len(frame) * 8 // 12
    nb = int.from_bytes(frame, "big")
    return nw, [(nb >> (12 * (nw - 1 - i))) & 0xFFF for i in range(nw)]


# ---------------------------------------------------------------------------
# Mode A ("archive"): maximum density, monolithic index addressing.
# Substitution errors are DETECTED (walk/CRC failure) but not corrected.
# ---------------------------------------------------------------------------
def armor_encode(payload):
    frame = build_frame(payload)
    nw, words = frame_words(frame)
    bits = 0
    for w in words:
        bits = (bits << 23) | golay_encode(w)
    wc = WalkCounter()
    L = 2
    while wc.total(L) <= bits:
        L += 1
    seq = encode_index(bits, L, wc)
    header = {"mode": "archive", "version": VERSION, "L": L, "W": nw,
              "payload_sha256": hashlib.sha256(payload).hexdigest()}
    return seq, header


def armor_decode(seq, W):
    wc = WalkCounter()
    N = decode_index(seq, wc)
    raw = N.to_bytes((23 * W + 7) // 8, "big")
    bitstr = "".join(format(b, "08b") for b in raw)[: 23 * W]
    words = []
    for i in range(W):
        c23 = int(bitstr[23 * i:23 * (i + 1)], 2)
        cw, _ = golay_decode(c23)
        words.append(cw >> 11)
    nb = 0
    for w in words:
        nb = (nb << 12) | w
    return parse_frame(nb.to_bytes(3 * W // 2, "big"))


# ---------------------------------------------------------------------------
# Mode B ("armor"): block-wise pool. Each 23-bit Golay codeword gets its own
# constraint-valid walk of fixed length Lb, and each block is an independent
# oligo molecule (standard DNA-storage pool model). Golay[23,12,7] protects
# the codeword bit-domain per block (t<=3). Sequence substitutions are
# DETECTED (loud walk/syndrome/CRC failure), not corrected; in-sequence
# substitution correction is future work.
# ---------------------------------------------------------------------------
def block_length(wc):
    """Smallest L with walk count > 2^23 - 1 (a full codeword space)."""
    L = 2
    while wc.total(L) <= (1 << 23) - 1:
        L += 1
    return L


def armor_encode_blocks(payload):
    frame = build_frame(payload)
    nw, words = frame_words(frame)
    wc = WalkCounter()
    Lb = block_length(wc)
    seq_parts = []
    for w in words:
        seq_parts.append(encode_index(golay_encode(w), Lb, wc))
    seq = "".join(seq_parts)
    header = {"mode": "armor", "version": VERSION, "Lb": Lb, "W": nw,
              "payload_sha256": hashlib.sha256(payload).hexdigest()}
    return seq, header


def armor_decode_blocks(seq, Lb, W):
    if len(seq) != Lb * W:
        raise ValueError("block framing mismatch")
    wc = WalkCounter()
    words = []
    nfix = 0
    for i in range(W):
        block = seq[Lb * i:Lb * (i + 1)]
        c23 = decode_index(block, wc)
        if c23 >= (1 << 23):
            raise ValueError("block index out of codeword range")
        cw, fx = golay_decode(c23)
        nfix += fx
        words.append(cw >> 11)
    nb = 0
    for w in words:
        nb = (nb << 12) | w
    return parse_frame(nb.to_bytes(3 * W // 2, "big")), nfix


# ---------------------------------------------------------------------------
# Forensic telemetry (exact counts; percentages are display-only).
# ---------------------------------------------------------------------------
def telemetry(seq):
    counts = {b: seq.count(b) for b in NTS}
    r = rc(seq)
    runs = 1
    mx = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            runs += 1
            mx = max(mx, runs)
        else:
            runs = 1
    cpg_w = sum(1 for i in range(len(seq) - 1) if seq[i:i + 2] == "CG")
    cpg_c = sum(1 for i in range(len(r) - 1) if r[i:i + 2] == "CG")
    apobec_w = sum(1 for i in range(len(seq) - 2) if seq[i:i + 3] in BANNED_TRI)
    apobec_c = sum(1 for i in range(len(r) - 2) if r[i:i + 3] in BANNED_TRI)
    gc = counts["G"] + counts["C"]
    n = len(seq)
    return {
        "length": n, "A": counts["A"], "C": counts["C"], "G": counts["G"], "T": counts["T"],
        "gc_pct": round(100.0 * gc / n, 2),
        "pr2_abs_dev": abs(counts["A"] - counts["T"]) + abs(counts["G"] - counts["C"]),
        "cpg_watson": cpg_w, "cpg_crick": cpg_c,
        "apobec3_watson": apobec_w, "apobec3_crick": apobec_c,
        "maxrun_watson": mx, "maxrun_crick": telemetry_runs(r),
        "seq_sha256": hashlib.sha256(seq.encode("ascii")).hexdigest(),
    }


def telemetry_runs(r):
    runs = 1
    mx = 1
    for i in range(1, len(r)):
        if r[i] == r[i - 1]:
            runs += 1
            mx = max(mx, runs)
        else:
            runs = 1
    return mx


def self_sha256():
    with open(__file__, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


# ---------------------------------------------------------------------------
# Zero-RNG machine-checked proofs.
# ---------------------------------------------------------------------------
def run_self_test():
    results = {}

    # P1: V4 closure, every element order <= 2, action closed on NTS.
    ok = True
    for m1 in MASK_OF.values():
        for m2 in MASK_OF.values():
            ok &= ((m1 ^ m2) in MASK_OF.values())
    for m in MASK_OF.values():
        ok &= (m ^ m == 0)
    for el in MASK_OF:
        for nt in NTS:
            ok &= v4_apply(el, nt) in NTS
    results["P1_v4_group_closure"] = bool(ok)

    # P2: mask semantics: transition / complement / transversion.
    ok = (v4_apply("T", "A") == "G" and v4_apply("T", "G") == "A"
          and v4_apply("T", "T") == "C" and v4_apply("T", "C") == "T")
    ok &= (v4_apply("R", "A") == "T" and v4_apply("R", "T") == "A"
           and v4_apply("R", "G") == "C" and v4_apply("R", "C") == "G")
    ok &= (v4_apply("S", "A") == "C" and v4_apply("S", "C") == "A"
           and v4_apply("S", "G") == "T" and v4_apply("S", "T") == "G")
    results["P2_v4_mask_semantics"] = bool(ok)

    # P3: duplex closure of the constraint set under reverse complement.
    ok = all(rc(m) in BANNED_PAIRS for m in BANNED_PAIRS)
    ok &= all(rc(m) in BANNED_TRI for m in BANNED_TRI)
    results["P3_duplex_rc_closure"] = bool(ok)

    # P4: every automaton state has at least one successor (no dead ends).
    ok = all(len(successors(s)) >= 1 for s in STATES)
    results["P4_automaton_live"] = bool(ok)

    # P5: Golay perfect syndrome bijection (2048 coset leaders of weight <= 3).
    ok = len(syn_table()) == 2048
    results["P5_golay_perfect_syndrome_bijection"] = bool(ok)

    # P6: Golay corrects every weight-<=3 error on deterministic words.
    test_words = [0x000, 0xFFF, 0xC75, 0x5A5, 0x123, 0xABC]
    ok = True
    for m in test_words:
        cw = golay_encode(m)
        for combo in [(0,), (5, 17), (1, 9, 22), (0, 11, 12)]:
            e = sum(1 << i for i in combo)
            fixed, _ = golay_decode(cw ^ e)
            ok &= (fixed == cw and (fixed >> 11) == m)
    results["P6_golay_t3_correction"] = bool(ok)

    # P7: index codec bijection on deterministic indices.
    wc = WalkCounter()
    L = 40
    tot = wc.total(L)
    ok = tot > 0
    for N in [0, 1, tot - 1, tot // 2, 2 ** 51, 2 ** 51 + 7]:
        if N >= tot:
            continue
        ok &= (decode_index(encode_index(N, L, wc), wc) == N)
    results["P7_index_codec_bijection"] = bool(ok)

    # P8: capacity lower bound — total walks >= 2^(L-1) for L in [8, 40]
    # (i.e. the constraint automaton carries at least 1 bit per nucleotide).
    ok = True
    for L in range(8, 41):
        ok &= wc.total(L) >= 2 ** (L - 1)
    results["P8_capacity_ge_1bit_per_nt"] = bool(ok)

    # P9: mode A round-trip + duplex constraints on the demo payload.
    demo = b"SZL Armor: estate clean-room duplex-safe archive. CpG=0, APOBEC3=0, MaxRun<=2, zero RNG."
    seq_a, hdr_a = armor_encode(demo)
    ok = armor_decode(seq_a, hdr_a["W"]) == demo
    t = telemetry(seq_a)
    ok &= (t["cpg_watson"] == 0 and t["cpg_crick"] == 0
           and t["apobec3_watson"] == 0 and t["apobec3_crick"] == 0
           and t["maxrun_watson"] <= 2 and t["maxrun_crick"] <= 2)
    results["P9_mode_archive_roundtrip_duplex_safe"] = bool(ok)

    # P10: mode A single substitution is DETECTED (loud), never silently wrong.
    ok = False
    try:
        corrupted = "".join(
            (COMP[c] if i == 7 else c) for i, c in enumerate(seq_a))
        armor_decode(corrupted, hdr_a["W"])
    except ValueError:
        ok = True
    results["P10_mode_archive_detects_substitution"] = bool(ok)

    # P11: mode B round-trip; a substituted block is DETECTED (loud), never
    # silently wrong. Honest scope: v0.1 DETECTS substitutions in both modes;
    # in-sequence substitution CORRECTION is future work (a local resync-able
    # constrained code). Golay corrects bit-domain errors per block only.
    seq_b, hdr_b = armor_encode_blocks(demo)
    out, fx = armor_decode_blocks(seq_b, hdr_b["Lb"], hdr_b["W"])
    ok = (out == demo and fx == 0)
    # Blocks are individual oligos (a pool): duplex safety holds per block.
    tb_list = [telemetry(seq_b[hdr_b["Lb"] * i:hdr_b["Lb"] * (i + 1)])
               for i in range(hdr_b["W"])]
    ok &= all(t["cpg_watson"] == 0 and t["cpg_crick"] == 0
              and t["apobec3_watson"] == 0 and t["apobec3_crick"] == 0
              and t["maxrun_watson"] <= 2 and t["maxrun_crick"] <= 2
              for t in tb_list)
    tb = tb_list[0]
    detected = False
    try:
        mid = hdr_b["Lb"] // 2
        mutated = seq_b[:mid] + COMP[seq_b[mid]] + seq_b[mid + 1:]
        armor_decode_blocks(mutated, hdr_b["Lb"], hdr_b["W"])
    except ValueError:
        detected = True
    ok &= detected
    results["P11_mode_armor_roundtrip_and_detection"] = bool(ok)

    # P12: determinism — two full runs are byte-identical.
    s2, h2 = armor_encode(demo)
    results["P12_determinism"] = bool(s2 == seq_a and h2 == hdr_a)

    # P13: zero-RNG attestation — no random module import in this source.
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    results["P13_zero_rng_source"] = (("import r" + "andom") not in src
                                      and ("from r" + "andom") not in src
                                      and ("num" + "py") not in src)

    passed = sum(1 for v in results.values() if v)
    total = len(results)
    receipt = {
        "module": "szl_armor",
        "version": VERSION,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zero_rng": True,
        "free_parameters": 0,
        "proofs": results,
        "passed": "%d/%d" % (passed, total),
        "all_pass": passed == total,
        "demo_mode_archive": {"L": hdr_a["L"], "W": hdr_a["W"], "telemetry": t},
        "demo_mode_armor": {"Lb": hdr_b["Lb"], "W": hdr_b["W"], "total_len": len(seq_b),
                            "telemetry": tb},
        "self_sha256": self_sha256(),
    }
    return receipt, seq_a, hdr_a, seq_b, hdr_b


def main():
    ap = argparse.ArgumentParser(description="SZL Armor — duplex-safe DNA archive codec")
    ap.add_argument("--self-test", action="store_true", help="run all zero-RNG proofs")
    ap.add_argument("--demo", action="store_true", help="encode demo payload, print FASTA + receipt")
    args = ap.parse_args()

    if args.self_test or args.demo:
        receipt, seq_a, hdr_a, seq_b, hdr_b = run_self_test()
        if args.self_test:
            os.makedirs("receipts", exist_ok=True)
            path = os.path.join("receipts", "szl_armor_v%s_selftest_receipt.json" % VERSION.replace(".", ""))
            with open(path, "w", encoding="utf-8") as fh:
                json.dump(receipt, fh, indent=2)
            print("PROOFS: " + receipt["passed"] + (" PASS" if receipt["all_pass"] else " FAIL"))
            print("receipt -> %s" % path)
            for k, v in receipt["proofs"].items():
                print("  [%s] %s" % ("PASS" if v else "FAIL", k))
            sys.exit(0 if receipt["all_pass"] else 1)
        # demo output
        print(">szlarmor|mode=archive|v=%s|L=%d|W=%d" % (VERSION, hdr_a["L"], hdr_a["W"]))
        print(seq_a)
        print(">szlarmor|mode=armor|v=%s|Lb=%d|W=%d" % (VERSION, hdr_b["Lb"], hdr_b["W"]))
        for i in range(hdr_b["W"]):
            print(seq_b[hdr_b["Lb"] * i:hdr_b["Lb"] * (i + 1)])
        print(json.dumps(receipt["demo_mode_armor"]["telemetry"], indent=2))
        return
    ap.print_help()


if __name__ == "__main__":
    main()
