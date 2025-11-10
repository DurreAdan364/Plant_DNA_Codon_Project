
# codon_usage.py
"""
Codon Usage Frequency Calculator
Usage: python codon_usage.py sample_cds.fasta
"""

import sys
from collections import Counter, defaultdict

# Optional plotting if matplotlib is available
try:
    import matplotlib.pyplot as plt
except Exception:
    plt = None

VALID_BASES = set("ATGCatgcNn")

def read_fasta(path):
    """Simple FASTA reader -> yields (header, sequence)"""
    with open(path, "r") as f:
        header = None
        seq_lines = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    yield header, "".join(seq_lines)
                header = line[1:].split()[0]
                seq_lines = []
            else:
                seq_lines.append(line)
        if header:
            yield header, "".join(seq_lines)

def clean_seq(s):
    s = s.strip().upper()
    return "".join([ch for ch in s if ch in "ATGCN"])

def codons_from_seq(seq, frame=0):
    """Return list of codons from sequence for given frame (0,1,2).
       Ignore incomplete codon at end."""
    seq = clean_seq(seq)
    start = frame
    end = start + ((len(seq) - start) // 3) * 3
    codons = [seq[i:i+3] for i in range(start, end, 3)]
    return codons

def analyze_fasta(path):
    total_counter = Counter()
    per_record = {}
    total_codons = 0

    for hdr, seq in read_fasta(path):
        codons = codons_from_seq(seq, frame=0)
        c = Counter(codons)
        per_record[hdr] = (c, sum(c.values()))
        total_counter.update(c)
        total_codons += sum(c.values())

    return total_counter, total_codons, per_record

def show_top(counter, n=10, total=0):
    print(f"Top {n} codons (count / frequency %):")
    for codon, count in counter.most_common(n):
        freq = (count / total * 100) if total else 0
        print(f"  {codon:>3} : {count:>5}  {freq:6.2f}%")
    print()

def plot_top(counter, total, top_n=15):
    if plt is None:
        print("matplotlib not available — skipping plot.")
        return
    items = counter.most_common(top_n)
    cods = [x[0] for x in items]
    counts = [x[1] for x in items]
    freqs = [c/total*100 for c in counts]
    plt.figure(figsize=(10,5))
    plt.bar(cods, freqs)
    plt.xlabel("Codon")
    plt.ylabel("Frequency (%)")
    plt.title("Top codon usage (%)")
    plt.tight_layout()
    plt.show()

def main():
    if len(sys.argv) < 2:
        print("Usage: python codon_usage.py <fasta_file>")
        sys.exit(1)
    path = sys.argv[1]
    total_counter, total_codons, per_record = analyze_fasta(path)
    print(f"Total codons counted: {total_codons}\n")
    show_top(total_counter, n=15, total=total_codons)

    # per record summary
    for hdr, (counter, tot) in per_record.items():
        print(f"Record: {hdr}  codons={tot}")
        show_top(counter, n=8, total=tot)

    # optional plot
    plot_top(total_counter, total_codons, top_n=15)

if __name__ == "__main__":
    main()
