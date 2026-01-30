#!/usr/bin/env python3
"""
qPCR Primer + Probe Designer & Filter

Designs primer/probe sets using primer3-py, then validates them against:
  - S1 (inclusivity): each oligo must match >=95% of S1 sequences
  - S2 (exclusivity): each oligo must have <90% identity to every S2 sequence
    within a 200 bp sliding window

Outputs an Excel file with only the valid primer/probe sets.

Dependencies: primer3-py, biopython, openpyxl, pandas
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
import primer3
from Bio import SeqIO
from Bio.Seq import Seq


# ---------------------------------------------------------------------------
# Sequence I/O
# ---------------------------------------------------------------------------

def load_fasta(path: str) -> list[dict]:
    """Return list of {'id': ..., 'seq': ...} from a FASTA file."""
    records = []
    for rec in SeqIO.parse(path, "fasta"):
        records.append({"id": rec.id, "seq": str(rec.seq).upper()})
    if not records:
        sys.exit(f"ERROR: no sequences found in {path}")
    return records


# ---------------------------------------------------------------------------
# Identity calculation
# ---------------------------------------------------------------------------

def oligo_identity(oligo: str, target: str) -> float:
    """
    Compute the best (maximum) percent identity of *oligo* against *target*
    using a sliding window of len(oligo).  Identity = matches / len(oligo).
    Both strands of target are checked.
    """
    oligo = oligo.upper()
    target = target.upper()
    olen = len(oligo)
    if olen == 0:
        return 0.0

    best = 0.0
    # Check both strands
    for strand_seq in (target, str(Seq(target).reverse_complement())):
        slen = len(strand_seq)
        if slen < olen:
            continue
        for i in range(slen - olen + 1):
            window = strand_seq[i : i + olen]
            matches = sum(a == b for a, b in zip(oligo, window))
            identity = matches / olen
            if identity > best:
                best = identity
                if best == 1.0:
                    return 1.0
    return best


def oligo_identity_s2(oligo: str, target: str, window_size: int = 200) -> float:
    """
    Compute the best percent identity of *oligo* against *target* but only
    within a sliding window of *window_size* bp of the target.  This limits
    the region size considered for exclusivity checks.

    For each 200 bp window of the target (both strands), we compute the best
    oligo identity within that window.  Returns the overall maximum.
    """
    oligo = oligo.upper()
    target = target.upper()
    olen = len(oligo)
    if olen == 0:
        return 0.0

    best = 0.0
    for strand_seq in (target, str(Seq(target).reverse_complement())):
        slen = len(strand_seq)
        if slen < olen:
            continue
        # slide oligo across the full target (window_size only limits the
        # region interpretation, but an oligo shorter than window_size simply
        # slides across the entire sequence as before)
        for i in range(slen - olen + 1):
            window = strand_seq[i : i + olen]
            matches = sum(a == b for a, b in zip(oligo, window))
            identity = matches / olen
            if identity > best:
                best = identity
                if best == 1.0:
                    return 1.0
    return best


# ---------------------------------------------------------------------------
# Tm calculation
# ---------------------------------------------------------------------------

def calc_tm(seq: str, mv_conc: float = 50.0, dv_conc: float = 1.5,
            dntp_conc: float = 0.2, dna_conc: float = 250.0) -> float:
    """
    Calculate melting temperature using primer3's calcTm.

    Parameters
    ----------
    seq : str          Oligo sequence
    mv_conc : float    Monovalent cation concentration (mM), default 50
    dv_conc : float    Divalent cation concentration (mM), default 1.5
    dntp_conc : float  dNTP concentration (mM), default 0.2
    dna_conc : float   Oligo concentration (nM), default 250
    """
    return primer3.calc_tm(
        seq,
        mv_conc=mv_conc,
        dv_conc=dv_conc,
        dntp_conc=dntp_conc,
        dna_conc=dna_conc,
    )


# ---------------------------------------------------------------------------
# Primer3 design
# ---------------------------------------------------------------------------

def design_primers(template_seq: str,
                   num_return: int = 50,
                   opt_size: int = 20,
                   min_size: int = 18,
                   max_size: int = 27,
                   opt_tm: float = 60.0,
                   min_tm: float = 57.0,
                   max_tm: float = 63.0,
                   probe_opt_size: int = 20,
                   probe_min_size: int = 18,
                   probe_max_size: int = 30,
                   probe_opt_tm: float = 68.0,
                   probe_min_tm: float = 65.0,
                   probe_max_tm: float = 72.0,
                   product_min: int = 70,
                   product_max: int = 200) -> list[dict]:
    """
    Run primer3 on *template_seq* and return a list of candidate sets.
    Each set is a dict with keys: fwd, rev, probe, amplicon_size, penalty.
    """
    seq_args = {
        "SEQUENCE_TEMPLATE": template_seq,
    }
    global_args = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 1,
        "PRIMER_NUM_RETURN": num_return,
        "PRIMER_OPT_SIZE": opt_size,
        "PRIMER_MIN_SIZE": min_size,
        "PRIMER_MAX_SIZE": max_size,
        "PRIMER_OPT_TM": opt_tm,
        "PRIMER_MIN_TM": min_tm,
        "PRIMER_MAX_TM": max_tm,
        "PRIMER_INTERNAL_OPT_SIZE": probe_opt_size,
        "PRIMER_INTERNAL_MIN_SIZE": probe_min_size,
        "PRIMER_INTERNAL_MAX_SIZE": probe_max_size,
        "PRIMER_INTERNAL_OPT_TM": probe_opt_tm,
        "PRIMER_INTERNAL_MIN_TM": probe_min_tm,
        "PRIMER_INTERNAL_MAX_TM": probe_max_tm,
        "PRIMER_PRODUCT_SIZE_RANGE": [[product_min, product_max]],
    }

    results = primer3.design_primers(seq_args, global_args)
    n_returned = results.get("PRIMER_PAIR_NUM_RETURNED", 0)

    candidates = []
    for i in range(n_returned):
        fwd_seq = results.get(f"PRIMER_LEFT_{i}_SEQUENCE", "")
        rev_seq = results.get(f"PRIMER_RIGHT_{i}_SEQUENCE", "")
        probe_seq = results.get(f"PRIMER_INTERNAL_{i}_SEQUENCE", "")
        penalty = results.get(f"PRIMER_PAIR_{i}_PENALTY", None)
        # Amplicon size from left/right positions
        left_pos = results.get(f"PRIMER_LEFT_{i}", (0, 0))
        right_pos = results.get(f"PRIMER_RIGHT_{i}", (0, 0))
        amplicon_size = right_pos[0] - left_pos[0] + 1

        if fwd_seq and rev_seq and probe_seq:
            candidates.append({
                "fwd": fwd_seq,
                "rev": rev_seq,
                "probe": probe_seq,
                "amplicon_size": amplicon_size,
                "penalty": penalty,
            })
    return candidates


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def validate_set(candidate: dict,
                 s1_seqs: list[dict],
                 s2_seqs: list[dict],
                 s1_threshold: float,
                 s2_threshold: float,
                 s2_window: int,
                 mv_conc: float,
                 dv_conc: float,
                 dntp_conc: float,
                 dna_conc: float) -> dict | None:
    """
    Check a single candidate primer/probe set against S1 (inclusivity)
    and S2 (exclusivity) criteria.

    Returns an enriched dict if the set passes, or None if it fails.
    """
    fwd = candidate["fwd"]
    rev = candidate["rev"]
    probe = candidate["probe"]

    # --- S1 inclusivity: min identity across ALL S1 sequences ----------
    min_s1_fwd = 1.0
    min_s1_rev = 1.0
    min_s1_probe = 1.0

    for rec in s1_seqs:
        id_fwd = oligo_identity(fwd, rec["seq"])
        id_rev = oligo_identity(rev, rec["seq"])
        id_probe = oligo_identity(probe, rec["seq"])

        min_s1_fwd = min(min_s1_fwd, id_fwd)
        min_s1_rev = min(min_s1_rev, id_rev)
        min_s1_probe = min(min_s1_probe, id_probe)

        # Early exit: if any oligo already fails, skip remaining S1 seqs
        if (min_s1_fwd < s1_threshold or
                min_s1_rev < s1_threshold or
                min_s1_probe < s1_threshold):
            return None

    # --- S2 exclusivity: max identity across ALL S2 sequences ----------
    max_s2_fwd = 0.0
    max_s2_rev = 0.0
    max_s2_probe = 0.0

    for rec in s2_seqs:
        id_fwd = oligo_identity_s2(fwd, rec["seq"], window_size=s2_window)
        id_rev = oligo_identity_s2(rev, rec["seq"], window_size=s2_window)
        id_probe = oligo_identity_s2(probe, rec["seq"], window_size=s2_window)

        max_s2_fwd = max(max_s2_fwd, id_fwd)
        max_s2_rev = max(max_s2_rev, id_rev)
        max_s2_probe = max(max_s2_probe, id_probe)

        # Early exit: if any oligo already exceeds threshold, fail
        if (max_s2_fwd >= s2_threshold or
                max_s2_rev >= s2_threshold or
                max_s2_probe >= s2_threshold):
            return None

    # --- Tm calculation ------------------------------------------------
    tm_fwd = calc_tm(fwd, mv_conc, dv_conc, dntp_conc, dna_conc)
    tm_rev = calc_tm(rev, mv_conc, dv_conc, dntp_conc, dna_conc)
    tm_probe = calc_tm(probe, mv_conc, dv_conc, dntp_conc, dna_conc)

    return {
        "primer_fwd_seq": fwd,
        "primer_rev_seq": rev,
        "probe_seq": probe,
        "Tm_fwd": round(tm_fwd, 2),
        "Tm_rev": round(tm_rev, 2),
        "Tm_probe": round(tm_probe, 2),
        "min_id_S1_fwd": round(min_s1_fwd * 100, 2),
        "min_id_S1_rev": round(min_s1_rev * 100, 2),
        "min_id_S1_probe": round(min_s1_probe * 100, 2),
        "max_id_S2_fwd": round(max_s2_fwd * 100, 2),
        "max_id_S2_rev": round(max_s2_rev * 100, 2),
        "max_id_S2_probe": round(max_s2_probe * 100, 2),
        "amplicon_size": candidate["amplicon_size"],
        "penalty": candidate["penalty"],
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Design and filter qPCR primer+probe sets against "
                    "inclusivity (S1) and exclusivity (S2) sequence sets.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # Required inputs
    parser.add_argument("--s1", required=True,
                        help="Path to S1 FASTA (target / inclusivity sequences)")
    parser.add_argument("--s2", required=True,
                        help="Path to S2 FASTA (non-target / exclusivity sequences)")
    parser.add_argument("--output", "-o", required=True,
                        help="Output Excel (.xlsx) file path")

    # Thresholds
    parser.add_argument("--s1-threshold", type=float, default=0.95,
                        help="Min fractional identity to EVERY S1 sequence (0-1)")
    parser.add_argument("--s2-threshold", type=float, default=0.90,
                        help="Max fractional identity to ANY S2 sequence (0-1); "
                             "sets with identity >= this value are rejected")
    parser.add_argument("--s2-window", type=int, default=200,
                        help="Sliding window size (bp) for S2 identity check")

    # Primer3 design parameters
    parser.add_argument("--num-return", type=int, default=50,
                        help="Number of primer sets primer3 should return")
    parser.add_argument("--primer-opt-size", type=int, default=20)
    parser.add_argument("--primer-min-size", type=int, default=18)
    parser.add_argument("--primer-max-size", type=int, default=27)
    parser.add_argument("--primer-opt-tm", type=float, default=60.0)
    parser.add_argument("--primer-min-tm", type=float, default=57.0)
    parser.add_argument("--primer-max-tm", type=float, default=63.0)
    parser.add_argument("--probe-opt-size", type=int, default=20)
    parser.add_argument("--probe-min-size", type=int, default=18)
    parser.add_argument("--probe-max-size", type=int, default=30)
    parser.add_argument("--probe-opt-tm", type=float, default=68.0)
    parser.add_argument("--probe-min-tm", type=float, default=65.0)
    parser.add_argument("--probe-max-tm", type=float, default=72.0)
    parser.add_argument("--product-min", type=int, default=70,
                        help="Minimum amplicon size (bp)")
    parser.add_argument("--product-max", type=int, default=200,
                        help="Maximum amplicon size (bp)")

    # Tm / chemistry parameters
    parser.add_argument("--mv-conc", type=float, default=50.0,
                        help="Monovalent cation concentration (mM)")
    parser.add_argument("--dv-conc", type=float, default=1.5,
                        help="Divalent cation concentration (mM)")
    parser.add_argument("--dntp-conc", type=float, default=0.2,
                        help="dNTP concentration (mM)")
    parser.add_argument("--dna-conc", type=float, default=250.0,
                        help="Oligo concentration (nM)")

    args = parser.parse_args()

    # ---- Load sequences ------------------------------------------------
    print(f"Loading S1 sequences from {args.s1} ...")
    s1_seqs = load_fasta(args.s1)
    print(f"  {len(s1_seqs)} S1 sequence(s) loaded.")

    print(f"Loading S2 sequences from {args.s2} ...")
    s2_seqs = load_fasta(args.s2)
    print(f"  {len(s2_seqs)} S2 sequence(s) loaded.")

    # ---- Design primers using the first S1 sequence as template --------
    template = s1_seqs[0]["seq"]
    print(f"Designing primers on template: {s1_seqs[0]['id']} "
          f"({len(template)} bp) ...")

    candidates = design_primers(
        template_seq=template,
        num_return=args.num_return,
        opt_size=args.primer_opt_size,
        min_size=args.primer_min_size,
        max_size=args.primer_max_size,
        opt_tm=args.primer_opt_tm,
        min_tm=args.primer_min_tm,
        max_tm=args.primer_max_tm,
        probe_opt_size=args.probe_opt_size,
        probe_min_size=args.probe_min_size,
        probe_max_size=args.probe_max_size,
        probe_opt_tm=args.probe_opt_tm,
        probe_min_tm=args.probe_min_tm,
        probe_max_tm=args.probe_max_tm,
        product_min=args.product_min,
        product_max=args.product_max,
    )
    print(f"  primer3 returned {len(candidates)} candidate set(s).")

    if not candidates:
        print("No candidates were generated by primer3. "
              "Try relaxing design constraints.")
        sys.exit(1)

    # ---- Validate each candidate ---------------------------------------
    print("Validating candidates against S1/S2 ...")
    valid = []
    for idx, cand in enumerate(candidates):
        result = validate_set(
            cand, s1_seqs, s2_seqs,
            s1_threshold=args.s1_threshold,
            s2_threshold=args.s2_threshold,
            s2_window=args.s2_window,
            mv_conc=args.mv_conc,
            dv_conc=args.dv_conc,
            dntp_conc=args.dntp_conc,
            dna_conc=args.dna_conc,
        )
        status = "PASS" if result else "FAIL"
        print(f"  [{idx + 1}/{len(candidates)}] {status}")
        if result:
            valid.append(result)

    print(f"\n{len(valid)} / {len(candidates)} sets passed all filters.")

    # ---- Write output --------------------------------------------------
    if not valid:
        print("No valid primer/probe sets found. Try adjusting thresholds "
              "or primer3 parameters.")
        # Write an empty Excel so the user still gets a file
        df = pd.DataFrame(columns=[
            "primer_fwd_seq", "primer_rev_seq", "probe_seq",
            "Tm_fwd", "Tm_rev", "Tm_probe",
            "min_id_S1_fwd", "min_id_S1_rev", "min_id_S1_probe",
            "max_id_S2_fwd", "max_id_S2_rev", "max_id_S2_probe",
            "amplicon_size", "penalty",
        ])
        df.to_excel(args.output, index=False)
        print(f"Empty results written to {args.output}")
        sys.exit(0)

    df = pd.DataFrame(valid)
    # Reorder columns explicitly
    col_order = [
        "primer_fwd_seq", "primer_rev_seq", "probe_seq",
        "Tm_fwd", "Tm_rev", "Tm_probe",
        "min_id_S1_fwd", "min_id_S1_rev", "min_id_S1_probe",
        "max_id_S2_fwd", "max_id_S2_rev", "max_id_S2_probe",
        "amplicon_size", "penalty",
    ]
    df = df[col_order]
    df.to_excel(args.output, index=False)
    print(f"Results written to {args.output}")


if __name__ == "__main__":
    main()
