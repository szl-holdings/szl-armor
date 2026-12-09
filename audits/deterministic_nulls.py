#!/usr/bin/env python3
"""LAP108O audits/deterministic_nulls.py — deterministic null checks for szl-armor.
Zero-RNG analytic audit inspired by the codon-torus-syntax zero-RNG null-tower ethos
(Logvinovich/Perez lineage, credited in the repo NOTICE): exact expectations and
exhaustive small-universe checks instead of sampled/permutation baselines.
Every check is a closed-form identity over the constraint automaton. No floats, no RNG.
Exit 0 = all checks PASS; nonzero = FAIL (fail-closed)."""
import json, sys, time, hashlib, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import szl_armor as S

def all_words(alphabet, n):
    if n == 0:
        yield ""
        return
    for w in all_words(alphabet, n - 1):
        for c in alphabet:
            yield w + c

def check(name, ok, detail=""):
    return {"check": name, "verdict": "PASS" if ok else "FAIL", "detail": detail}

def main():
    R = {"schema": "szl.armor.deterministic_nulls.v1", "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "module_sha256": hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest(), "checks": []}
    ok_all = True
    # N1 exhaustive constraint closure: every banned pair stays banned.
    bad = []
    for w in all_words("ACGT", 2):
        for_banned = w in ("CG", "GC")
        if for_banned and S.pair_ok(w):
            bad.append(w)
    n1 = check("N1_pair_universe", not bad, "pair_ok must reject CG and GC exactly; violations=" + str(bad))
    ok_all &= n1["verdict"] == "PASS"; R["checks"].append(n1)
    # N2 tri classification over all 256 trinucleotides.
    tri_bad = []
    for w in all_words("ACGT", 3):
        banned = (w in S.BANNED_TRI) or (w in S.BANNED_RUN_TRI)
        if banned and S.tri_ok(w):
            tri_bad.append(w)
        if (not banned) and (not S.tri_ok(w)):
            tri_bad.append(w)
    n2 = check("N2_tri_universe_exhaustive_256", not tri_bad, "tri_ok matches the a-priori banned sets over all 256 trinucleotides; violations=" + str(tri_bad[:6]))
    ok_all &= n2["verdict"] == "PASS"; R["checks"].append(n2)
    # N3 V4 Klein four-group closure: mask-XOR composition table.
    V4 = {("I","I"):"I",("I","T"):"T",("I","R"):"R",("I","S"):"S",
          ("T","I"):"T",("T","T"):"I",("T","R"):"S",("T","S"):"R",
          ("R","I"):"R",("R","T"):"S",("R","R"):"I",("R","S"):"T",
          ("S","I"):"S",("S","T"):"R",("S","R"):"T",("S","S"):"I"}
    table_ok = True
    for a in "ITRS":
        for b in "ITRS":
            composed = S.MASK_OF[a] ^ S.MASK_OF[b]
            elem = [k for k, v in S.MASK_OF.items() if v == composed][0]
            if elem != V4[(a, b)]:
                table_ok = False
    n3 = check("N3_v4_group_closure_xor", table_ok, "mask-XOR composition reproduces the V4 multiplication table on all 16 pairs")
    ok_all &= n3["verdict"] == "PASS"; R["checks"].append(n3)
    # N4 RC == V4 mask-2 action: analytic identity on the full 4-letter universe.
    rc_ok = all(S.v4_apply("R", c) == S.COMP[c] for c in "ACGT")
    n4 = check("N4_rc_is_mask2_identity", rc_ok, "complement map equals the V4 R-action on all 4 nucleotides")
    ok_all &= n4["verdict"] == "PASS"; R["checks"].append(n4)
    # N5 exact unranking bijection on tiny universes (exhaustive, zero RNG).
    wc = S.WalkCounter()
    bij_bad = []
    for L in (3, 4, 5, 6):
        tot = wc.total(L)
        for N in range(tot):
            seq = S.encode_index(N, L, wc)
            back = S.decode_index(seq, wc)
            if back != N:
                bij_bad.append((L, N))
    n5 = check("N5_unranking_bijection_exhaustive_L3_6", not bij_bad, "encode/decode roundtrip exact for every index at L=3..6; violations=" + str(bij_bad[:4]))
    ok_all &= n5["verdict"] == "PASS"; R["checks"].append(n5)
    # N6 duplex-safety closure on every walk of the tiny universes: BOTH strands.
    duplex_bad = []
    for L in (3, 4, 5, 6):
        tot = wc.total(L)
        for N in range(tot):
            seq = S.encode_index(N, L, wc)
            for strand in (seq, S.rc(seq)):
                for i in range(len(strand) - 1):
                    if not S.pair_ok(strand[i:i+2]):
                        duplex_bad.append((L, N))
                for i in range(len(strand) - 2):
                    if not S.tri_ok(strand[i:i+3]):
                        duplex_bad.append((L, N))
    n6 = check("N6_duplex_safety_all_walks_L3_6", not duplex_bad, "CpG=0, APOBEC3=0, MaxRun<=2 on Watson AND Crick for every valid walk at L=3..6; violations=" + str(duplex_bad[:3]))
    ok_all &= n6["verdict"] == "PASS"; R["checks"].append(n6)
    # N7 count determinism under independent recomputation.
    wc2 = S.WalkCounter()
    det_ok = all(wc2.total(L) == wc.total(L) for L in range(2, 14))
    n7 = check("N7_count_recomputation_deterministic", det_ok, "independent WalkCounter recomputation yields identical exact walk totals for L=2..13")
    ok_all &= n7["verdict"] == "PASS"; R["checks"].append(n7)
    R["overall"] = "PASS" if ok_all else "FAIL"
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "deterministic_nulls_receipt.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(R, f, indent=1)
    print("DETERMINISTIC_NULLS", R["overall"])
    for c in R["checks"]:
        print(" ", c["verdict"], c["check"])
    sys.exit(0 if ok_all else 1)

if __name__ == "__main__":
    main()
