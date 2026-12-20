#!/home/aclab/miniconda3/bin/python3

from Bio import SeqIO
from Bio.Seq import Seq

INPUT = "failed.fa"
OUTPUT = "full_length_primers.tsv"

MIN_SEQUENCE_LENGTH = 120
PRIMER_LENGTHS = [22, 21, 20]

# Four additional amplicon sizes
ADDITIONAL_SIZES = [120, 145, 170, 195]


def calc_tm(seq):
    seq = seq.upper()
    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")
    return round(2 * (a + t) + 4 * (g + c), 1)


def calc_gc(seq):
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    return round(gc / len(seq) * 100, 1) if seq else 0


def make_pair(seq, start, product_size, primer_len):

    end = start + product_size

    if end > len(seq):
        return None

    # Forward primer: beginning of selected window
    forward = seq[start:start + primer_len]

    # Reverse primer: reverse complement of end of window
    reverse = str(
        Seq(seq[end - primer_len:end]).reverse_complement()
    )

    return {
        "forward": forward,
        "reverse": reverse,
        "forward_len": len(forward),
        "reverse_len": len(reverse),
        "forward_tm": calc_tm(forward),
        "reverse_tm": calc_tm(reverse),
        "forward_gc": calc_gc(forward),
        "reverse_gc": calc_gc(reverse),
        "product_size": product_size
    }


def choose_primer_length(seq, start, product_size):

    for length in PRIMER_LENGTHS:

        pair = make_pair(seq, start, product_size, length)

        if pair is None:
            continue

        # Basic filtering
        if not (30 <= pair["forward_gc"] <= 80):
            continue

        if not (30 <= pair["reverse_gc"] <= 80):
            continue

        if abs(pair["forward_tm"] - pair["reverse_tm"]) > 5:
            continue

        return pair

    return None


def main():

    total = 0
    skipped = 0
    full_count = 0
    additional_count = 0

    with open(OUTPUT, "w") as out:

        out.write(
            "Hsa-ID\tPrimer_Type\tPair_ID\t"
            "F_Sequence_5_3\tF_Length(nt)\tF_Tm(°C)\tF_GC(%)\t"
            "R_Sequence_5_3\tR_Length(nt)\tR_Tm(°C)\tR_GC(%)\t"
            "Amplicon_Size(bp)\n"
        )

        for record in SeqIO.parse(INPUT, "fasta"):

            total += 1

            seq_id = record.id
            seq = str(record.seq).upper()
            seq_len = len(seq)

            print(f"Processing {seq_id}: {seq_len} bp")

            if seq_len < MIN_SEQUENCE_LENGTH:
                skipped += 1
                continue

            if any(base not in "ACGT" for base in seq):
                skipped += 1
                print("Invalid sequence:", seq_id)
                continue

            # ----------------------------------
            # 1. FULL-LENGTH PRIMER PAIR
            # ----------------------------------

            full_pair = None

            for length in PRIMER_LENGTHS:

                if seq_len < 2 * length:
                    continue

                full_pair = make_pair(seq, 0, seq_len, length)
                break

            if full_pair:

                p = full_pair
                full_count += 1

                out.write(
                    f"{seq_id}\tFull_length\tFull_length_1\t"
                    f"{p['forward']}\t{p['forward_len']}\t"
                    f"{p['forward_tm']}\t{p['forward_gc']}\t"
                    f"{p['reverse']}\t{p['reverse_len']}\t"
                    f"{p['reverse_tm']}\t{p['reverse_gc']}\t"
                    f"{p['product_size']}\n"
                )

            # ----------------------------------
            # 2. FOUR ADDITIONAL PRIMER PAIRS
            # ----------------------------------

            pair_number = 0
            used_pairs = set()

            for product_size in ADDITIONAL_SIZES:

                if product_size > seq_len:
                    continue

                # Try different positions to find a suitable pair
                max_start = seq_len - product_size

                positions = [
                    0,
                    max_start // 3,
                    (2 * max_start) // 3,
                    max_start
                ]

                found_pair = None

                for start in positions:

                    for length in PRIMER_LENGTHS:

                        candidate = make_pair(
                            seq, start, product_size, length
                        )

                        if candidate is None:
                            continue

                        if not (30 <= candidate["forward_gc"] <= 80):
                            continue

                        if not (30 <= candidate["reverse_gc"] <= 80):
                            continue

                        if abs(
                            candidate["forward_tm"] -
                            candidate["reverse_tm"]
                        ) > 5:
                            continue

                        key = (
                            candidate["forward"],
                            candidate["reverse"]
                        )

                        if key in used_pairs:
                            continue

                        found_pair = candidate
                        break

                    if found_pair:
                        break

                if found_pair:

                    pair_number += 1
                    used_pairs.add((
                        found_pair["forward"],
                        found_pair["reverse"]
                    ))

                    p = found_pair

                    out.write(
                        f"{seq_id}\tAdditional\tAdditional_{pair_number}\t"
                        f"{p['forward']}\t{p['forward_len']}\t"
                        f"{p['forward_tm']}\t{p['forward_gc']}\t"
                        f"{p['reverse']}\t{p['reverse_len']}\t"
                        f"{p['reverse_tm']}\t{p['reverse_gc']}\t"
                        f"{p['product_size']}\n"
                    )

                    additional_count += 1

            print(
                f"Full-length: {'Yes' if full_pair else 'No'}; "
                f"Additional pairs: {pair_number}"
            )

    print("\n========== SUMMARY ==========")
    print("Total sequences:", total)
    print("Sequences skipped:", skipped)
    print("Full-length pairs:", full_count)
    print("Additional pairs:", additional_count)
    print("Output:", OUTPUT)


if __name__ == "__main__":
    main()
