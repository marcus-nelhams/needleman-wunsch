# Needleman-Wunsch Sequence Alignment

Marcus Nelhams, San José State University

This project aligns real protein sequences with the **Needleman-Wunsch**
algorithm, a dynamic programming method that finds the best way to line up two
sequences. It then compares Needleman-Wunsch with a naive recursive method that
tries every possibility, to show how much faster dynamic programming is.

The program runs in three steps:

1. **Load the data.** It downloads protein sequences from
   [UniProt](https://www.uniprot.org/): hemoglobin beta from human, mouse and
   chicken, and the spike protein from SARS-CoV-2 and SARS-CoV-1. The files are
   saved in `data/`. The program only downloads them if they are missing, and
   this repository already includes them.
2. **Align the sequences.** It aligns every pair in each dataset and reports a
   score and the percent of letters that match.
3. **Compare speed and memory.** It times both methods on short pieces of
   hemoglobin, then runs Needleman-Wunsch alone on longer pieces of the spike
   protein.

## How to run

You only need **Python 3**. The code uses the standard library, so there is
nothing to install. From the project folder, run:

```bash
python run.py
```

If you use [uv](https://docs.astral.sh/uv/), `uv run termproject` also works.

## Output

The program prints each step as it runs and saves two files:

- `results/alignments.txt`: the full alignment for every pair of sequences, with
  gaps shown as `-`
- `results/benchmark.csv`: the timing and memory results, which open in Excel or
  Google Sheets

## Results

### Alignments

| Sequences | Score | Identity |
|---|---|---|
| Human vs Mouse hemoglobin | 89 | 80.3% |
| Human vs Chicken hemoglobin | 57 | 69.4% |
| Mouse vs Chicken hemoglobin | 45 | 65.3% |
| SARS-CoV-2 vs SARS-CoV-1 spike | 656 | 76.8% |

*Identity* is the percent of aligned positions where both letters match.

Here is the human vs mouse hemoglobin alignment. A `|` marks a position where
both letters match:

```
Human   1  MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLS
           |||||  || ||  |||||| |||||||||||||||||||| | ||||||
Mouse   1  MVHLTDAEKAAVSCLWGKVNSDEVGGEALGRLLVVYPWTQRYFDSFGDLS

Human  51  TPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVD
              | ||| |||||||||  || ||| ||| |||||| ||||||||||||
Mouse  51  SASAIMGNAKVKAHGKKVITAFNDGLNHLDSLKGTFASLSELHCDKLHVD

Human 101  PENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH
           |||||||||  | || || || |||  ||| |||||||| |||||||
Mouse 101  PENFRLLGNMIVIVLGHHLGKDFTPAAQAAFQKVVAGVATALAHKYH
```

The two proteins are the same length and line up without any gaps. The spike
protein alignment is too long to show here, so see `results/alignments.txt`.

Human and mouse hemoglobin are the most similar, which fits evolution: both are
mammals, while birds split off much earlier. The two spike proteins share about
three quarters of their letters, so the two viruses are related but clearly
different.

### Speed

Both methods always find the same best score, but the naive method slows down
very quickly as the sequences get longer. The short tests align the first few
letters of human and mouse hemoglobin. The long test aligns the first 1,000
letters of the SARS-CoV-2 and SARS-CoV-1 spike proteins.

| Proteins | Length | Needleman-Wunsch | Naive recursion |
|---|---|---|---|
| Human vs Mouse hemoglobin | 6 | 0.02 ms | 1.6 ms |
| Human vs Mouse hemoglobin | 8 | 0.02 ms | 49 ms |
| Human vs Mouse hemoglobin | 10 | 0.03 ms | 1,472 ms |
| SARS-CoV-2 vs SARS-CoV-1 spike | 1,000 | 289 ms | far too slow to run |

Each extra pair of letters makes the naive method about 30 times slower. Real
proteins have hundreds of letters, so only Needleman-Wunsch is practical. The
cost is memory: Needleman-Wunsch stores a table that grows with the square of
the length (about 35 MB for 1,000 letters), while the naive method stores
almost nothing.
