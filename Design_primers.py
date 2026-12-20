#!/home/aclab/miniconda3/bin/python3

import primer3
from Bio import SeqIO

INPUT_FILE = "sree.fa"
OUTPUT_FILE = "output.txt"
LESS_FILE = "less.fa"
FAILED_FILE = "failed.fa"

MAX_PRIMER_PAIRS = 10

# Different amplicon-size ranges
PRODUCT_RANGES = [
    [120, 129],
    [130, 139],
    [140, 149],
    [150, 159],
    [160, 169],
    [170, 179],
    [180, 189],
    [190, 200]
]


def calculate_gc_content(seq):
    gc_count = sum(base in "GCgc" for base in seq)
    return round(gc_count / len(seq) * 100, 2) if seq else 0


def design_primers(seq_id, seq_str, product_range):

    seq_len = len(seq_str)

    # IMPORTANT: Skip ranges larger than the sequence
    if seq_len < product_range[0]:
        return {}

    results = primer3.bindings.design_primers(
        {
            'SEQUENCE_ID': seq_id,
            'SEQUENCE_TEMPLATE': seq_str,
            'SEQUENCE_INCLUDED_REGION': [0, seq_len]
        },
        {
            'PRIMER_TASK': 'generic',
            'PRIMER_PICK_LEFT_PRIMER': 1,
            'PRIMER_PICK_RIGHT_PRIMER': 1,

            'PRIMER_MIN_SIZE': 20,
            'PRIMER_OPT_SIZE': 22,
            'PRIMER_MAX_SIZE': 25,

            'PRIMER_MIN_TM': 55.0,
            'PRIMER_OPT_TM': 60.0,
            'PRIMER_MAX_TM': 65.0,

            'PRIMER_MIN_GC': 30.0,
            'PRIMER_OPT_GC_PERCENT': 50.0,
            'PRIMER_MAX_GC': 80.0,

            'PRIMER_MAX_POLY_X': 5,

            'PRIMER_PRODUCT_SIZE_RANGE': [product_range],

            'PRIMER_NUM_RETURN': 10
        }
    )

    return results


def get_primer_pairs(results):

    pairs = []

    num_pairs = results.get('PRIMER_PAIR_NUM_RETURNED', 0)

    for i in range(num_pairs):

        f_seq = results[f"PRIMER_LEFT_{i}_SEQUENCE"]
        r_seq = results[f"PRIMER_RIGHT_{i}_SEQUENCE"]

        f_tm = results[f"PRIMER_LEFT_{i}_TM"]
        r_tm = results[f"PRIMER_RIGHT_{i}_TM"]

        product_size = results[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]

        pairs.append({
            'forward': f_seq,
            'reverse': r_seq,
            'forward_tm': f_tm,
            'reverse_tm': r_tm,
            'forward_gc': calculate_gc_content(f_seq),
            'reverse_gc': calculate_gc_content(r_seq),
            'product_size': product_size
        })

    return pairs


total_circrnas = 0
successful_circrnas = 0
failed_circrnas = 0
short_circrnas = 0
total_primer_pairs = 0


with open(OUTPUT_FILE, "w") as out, \
     open(LESS_FILE, "w") as less_out, \
     open(FAILED_FILE, "w") as failed_out:

    # Output header
    out.write(
        "ID\tPrimer_Pair\tForward_Primer\tForward_Tm\t"
        "Forward_GC%\tReverse_Primer\tReverse_Tm\t"
        "Reverse_GC%\tProduct_Size\n"
    )

    for record in SeqIO.parse(INPUT_FILE, "fasta"):

        total_circrnas += 1

        seq_id = record.id
        seq_str = str(record.seq).upper()
        seq_len = len(seq_str)

        # Step 1: Short sequences
        if seq_len < 120:

            short_circrnas += 1

            less_out.write(f">{seq_id}\n{seq_str}\n")

            continue

        # Step 2: Collect primer pairs from different size ranges
        all_pairs = []

        used_product_sizes = set()
        used_primer_pairs = set()

        for product_range in PRODUCT_RANGES:

            # Skip incompatible product-size ranges
            if seq_len < product_range[0]:
                continue

            results = design_primers(
                seq_id,
                seq_str,
                product_range
            )

            pairs = get_primer_pairs(results)

            # Retain one pair from each size range
            for pair in pairs:

                pair_key = (
                    pair['forward'],
                    pair['reverse']
                )

                product_size = pair['product_size']

                if pair_key in used_primer_pairs:
                    continue

                if product_size in used_product_sizes:
                    continue

                all_pairs.append(pair)

                used_primer_pairs.add(pair_key)
                used_product_sizes.add(product_size)

                break

        # Step 3: Fill remaining slots using general 120-200 bp range
        if len(all_pairs) < MAX_PRIMER_PAIRS:

            results = design_primers(
                seq_id,
                seq_str,
                [120, 200]
            )

            pairs = get_primer_pairs(results)

            for pair in pairs:

                pair_key = (
                    pair['forward'],
                    pair['reverse']
                )

                product_size = pair['product_size']

                if pair_key in used_primer_pairs:
                    continue

                if product_size in used_product_sizes:
                    continue

                all_pairs.append(pair)

                used_primer_pairs.add(pair_key)
                used_product_sizes.add(product_size)

                if len(all_pairs) >= MAX_PRIMER_PAIRS:
                    break

        # Step 4: Save failed sequences only in failed.fa
        if len(all_pairs) == 0:

            failed_circrnas += 1

            failed_out.write(f">{seq_id}\n{seq_str}\n")

            continue

        # Step 5: Write successful primer pairs
        successful_circrnas += 1

        all_pairs.sort(key=lambda x: x['product_size'])

        total_primer_pairs += len(all_pairs)

        for i, pair in enumerate(all_pairs, start=1):

            out.write(
                f"{seq_id}\tPair_{i}\t"
                f"{pair['forward']}\t"
                f"{pair['forward_tm']:.2f}\t"
                f"{pair['forward_gc']}\t"
                f"{pair['reverse']}\t"
                f"{pair['reverse_tm']:.2f}\t"
                f"{pair['reverse_gc']}\t"
                f"{pair['product_size']}\n"
            )


# Step 6: Final summary
print("\n========== PRIMER DESIGN SUMMARY ==========")

print(f"Total circRNAs: {total_circrnas}")
print(f"circRNAs with primers: {successful_circrnas}")
print(f"circRNAs without primers: {failed_circrnas}")
print(f"circRNAs shorter than 120 bp: {short_circrnas}")
print(f"Total primer pairs generated: {total_primer_pairs}")

print("\n========== OUTPUT FILES ==========")
print(f"Primer results: {OUTPUT_FILE}")
print(f"Short sequences: {LESS_FILE}")
print(f"Failed sequences: {FAILED_FILE}")

print("\nPrimer design completed successfully!")
