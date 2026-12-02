"""Term project: Needleman-Wunsch sequence alignment.

Run everything with:  python run.py
"""

import time
import tracemalloc
import urllib.request
from pathlib import Path

from .alignment import needleman_wunsch, naive_alignment, percent_identity

DATA_DIR = Path("data")
RESULTS_DIR = Path("results")

# The two datasets: UniProt accession numbers for each protein
DATASETS = {
    "hbb": ["P68871", "P02088", "P02112"],  # hemoglobin beta: human, mouse, chicken
    "spike": ["P0DTC2", "P59594"],  # spike protein: SARS-CoV-2, SARS-CoV-1
}


# ---------- Data ----------


def download_dataset(name, accessions):
    """Download protein sequences from UniProt and save them as one FASTA file."""
    path = DATA_DIR / f"{name}.fasta"
    if path.exists():
        return path
    DATA_DIR.mkdir(exist_ok=True)
    text = ""
    for acc in accessions:
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        with urllib.request.urlopen(url) as response:
            text += response.read().decode()
    path.write_text(text)
    return path


def read_fasta(path):
    """Return a list of (name, sequence) from a FASTA file."""
    sequences = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            # ">sp|P68871|HBB_HUMAN Hemoglobin..." -> "HBB_HUMAN"
            name = line.split()[0].split("|")[-1]
            sequences.append([name, ""])
        elif line.strip():
            sequences[-1][1] += line.strip()
    return sequences


def show_alignment(name_a, aligned_a, name_b, aligned_b, width=50):
    """Print an alignment in rows, with | under each position where the letters match."""
    for k in range(0, len(aligned_a), width):
        row_a, row_b = aligned_a[k:k + width], aligned_b[k:k + width]
        matches = "".join("|" if x == y and x != "-" else " " for x, y in zip(row_a, row_b))
        print(f"    {name_a:<12} {row_a}")
        print(f"    {'':<12} {matches}")
        print(f"    {name_b:<12} {row_b}\n")


# ---------- Measuring time and memory ----------


def measure(function, *args):
    """Run a function and return (result, time in milliseconds, peak memory in KB).

    The function runs twice: once to time it, and once to measure memory,
    because measuring memory slows the code down and would spoil the timing.
    """
    start = time.perf_counter()
    result = function(*args)
    milliseconds = (time.perf_counter() - start) * 1000

    tracemalloc.start()
    function(*args)
    peak_kb = tracemalloc.get_traced_memory()[1] / 1024
    tracemalloc.stop()
    return result, milliseconds, peak_kb


# ---------- Main program ----------


def main():
    RESULTS_DIR.mkdir(exist_ok=True)

    # Step 1: load the data
    print("STEP 1: Load the data")
    datasets = {}
    for name, accessions in DATASETS.items():
        path = download_dataset(name, accessions)
        datasets[name] = read_fasta(path)
        info = ", ".join(f"{n} ({len(s)} letters)" for n, s in datasets[name])
        print(f"  {path}: {info}")

    # Step 2: align every pair of sequences in each dataset
    print("\nSTEP 2: Align the sequences with Needleman-Wunsch")
    report = ""
    for name, seqs in datasets.items():
        for i in range(len(seqs)):
            for j in range(i + 1, len(seqs)):
                (name_a, a), (name_b, b) = seqs[i], seqs[j]
                score, aligned_a, aligned_b = needleman_wunsch(a, b)
                identity = percent_identity(aligned_a, aligned_b)
                print(f"  {name_a} vs {name_b}: score = {score}, identity = {identity:.1f}%")
                # Show the human pairs in full; the rest are in alignments.txt
                if name_a == "HBB_HUMAN":
                    print()
                    show_alignment(name_a, aligned_a, name_b, aligned_b)
                report += f"{name_a} vs {name_b}\nscore = {score}, identity = {identity:.1f}%\n"
                for k in range(0, len(aligned_a), 60):
                    report += f"\n{aligned_a[k:k + 60]}\n{aligned_b[k:k + 60]}\n"
                report += "\n" + "=" * 60 + "\n\n"
    (RESULTS_DIR / "alignments.txt").write_text(report)
    print(f"  Full alignments saved to {RESULTS_DIR / 'alignments.txt'}")

    # Step 3: compare speed and memory of the two methods
    print("\nSTEP 3: Compare Needleman-Wunsch with naive recursion")
    print("  (using the first n letters of human and mouse hemoglobin)\n")
    human, mouse = datasets["hbb"][0][1], datasets["hbb"][1][1]
    needleman_wunsch(human[:2], mouse[:2])  # warm-up run so the first timing is fair

    print(f"  {'n':>3} | {'NW time':>11} | {'Naive time':>11} | {'NW memory':>9} | {'Naive memory':>12}")
    print("  " + "-" * 59)
    csv = "n,nw_time_ms,naive_time_ms,nw_memory_kb,naive_memory_kb\n"
    for n in [2, 4, 6, 8, 10]:
        a, b = human[:n], mouse[:n]
        (nw_score, _, _), nw_time, nw_mem = measure(needleman_wunsch, a, b)
        naive_score, naive_time, naive_mem = measure(naive_alignment, a, b)
        assert nw_score == naive_score  # both methods must agree
        print(f"  {n:>3} | {nw_time:>8.3f} ms | {naive_time:>8.3f} ms | {nw_mem:>6.1f} KB | {naive_mem:>9.1f} KB")
        csv += f"{n},{nw_time:.3f},{naive_time:.3f},{nw_mem:.1f},{naive_mem:.1f}\n"
    print("  Both methods found the same best score every time.")

    # Naive recursion is far too slow for longer sequences, so only NW runs here
    print("\n  Needleman-Wunsch on longer sequences")
    print("  (using the first n letters of the SARS-CoV-2 and SARS-CoV-1 spike proteins)\n")
    print(f"  {'n':>5} | {'NW time':>11} | {'NW memory':>12}")
    print("  " + "-" * 35)
    sars2, sars1 = datasets["spike"][0][1], datasets["spike"][1][1]
    for n in [100, 250, 500, 1000]:
        _, nw_time, nw_mem = measure(needleman_wunsch, sars2[:n], sars1[:n])
        print(f"  {n:>5} | {nw_time:>8.1f} ms | {nw_mem:>9.1f} KB")
        csv += f"{n},{nw_time:.3f},,{nw_mem:.1f},\n"
    (RESULTS_DIR / "benchmark.csv").write_text(csv)
    print(f"\n  Timing results saved to {RESULTS_DIR / 'benchmark.csv'}")
