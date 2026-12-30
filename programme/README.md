# Checking the counts for groups of order 2ⁿ · p

For 0 ≤ n ≤ 11 and an odd prime p, `python3 programme/anzahl.py n p`
prints the summands and the total. For example, `python3 programme/anzahl.py 11 3`
gives **214600161159712839** for order 6144. This standalone program requires
only Python. It reads the sums from its own tables. The assumption that p is
prime still applies. The program warns when its primality test is inconclusive
for very large p. Python may limit decimal input and output lengths.

## Requirements for verification

Linux on x86-64 (BMI2 for the full rerun), Bash, Python 3.10 or later with the standard library,
g++ with C++20, OpenMP and 128-bit integers, GNU time at `/usr/bin/time`,
`cmp` and `sha256sum`. The programs are compiled with `-march=native` for the
processor running the check. The extracted project must allow writes
to `lauf/`. Verification uses at most five computing threads and is
designed to run within 8 GiB. It requires neither network access nor a
local GAP installation. Only the full rerun also needs NumPy to sort
the candidate identifiers.

## Commands

From the project directory, run either command.

```bash
bash programme/nachpruefen.sh
bash programme/nachpruefen.sh --neu
```

You can also run the script from another directory. Quote paths containing
spaces, for example `bash "../My files/2_Projekt/programme/nachpruefen.sh"`.
A successful check ends with **214600161159712839**. A mismatch stops the
check with a nonzero exit status and identifies the comparison and values.

### Short check

The short checks took 14 to 16 seconds. The time depends on the hardware.

1. The exclusion rules regenerate the profile lists. The check compares
   the stored methods, exports and calibration data by profile. For a
   nonnormal Sylow p-subgroup it also compares the fixed-space profiles.
   For cyclic targets it distinguishes missing entries from explicit zeros.
2. Through n = 10 it recomputes classes one and two for a normal Sylow p-subgroup and
   the cases with cyclic Frattini subgroup for all targets.
   For a nonnormal Sylow p-subgroup it runs `rand.py`, `zwei.py` and
   the newly compiled rank counter. Independent steps run in parallel.
3. It checks the sums in `anzahl.py`, the existence criterion, the
   command line and the supplied catalogue up to order 50000.
   All 11163 totals for 0 ≤ n ≤ 9 agree. This checks the terms only in
   combination. The catalogue gives no number for the
   14 relevant orders with n = 10 and eight with n = 11, including 3072 and 6144.
4. At n = 11 it compares 633 normal contributions with the profiles and exports.
   It checks 432 positive entries for p = 3 and 191 for p ≥ 5 between
   the construction and the fixed point computation. Totals are checked
   separately. For p = 3 it reads the 25 and 49 parts in `daten/wirkung/n11b/`,
   recomputes sums by order and profile, reconstructs the full sequence
   of 16-byte identifiers for each dimension and compares its digest.
   It uses `zusammen11b.py` in a fresh directory to merge the checked
   subtotals with class two.
   The ZIP stores each identifier as a line of 32 hexadecimal digits in
   an `.ids.hex` file. Verification restores the original bytes only in
   the working copy and checks them against the logs.
   `beweis/tabellen.py --check` compares the generated tables
   in both languages with the CSV files without overwriting anything.

### Full rerun

The rerun through n = 10 took 5 minutes and 45 seconds. It compiles all C++ counters for
the main methods from source. Each method runs on smaller orders first.
At n = 10 it covers all 70 profiles for a₁ and all 242 profile and
target pairs for j ≥ 2. For bⱼ it compares the layer-by-layer construction
at two settings with the fixed-point computation and the boundary cases.
For j = 1 it also counts index-two extensions from 16 group lists.
The two settings of the construction are variants of the same method.

At n = 11 the rerun covers 109 profiles for each of j = 0, 1 and 415 further
profile and target pairs. It runs both methods in full for the nonnormal
cases. The index-two check ends at n = 10.

For p = 3, `bau11b.sh` compiles `wirkung11b.cpp` with its source identifier.
`lauf11b.py` first runs through n = 10 and then through n = 11. Progress
is recorded in `daten/wirkung/aufbau-11/zeiten_p3_j*.txt` in the new working
directory. `teile11b.py` requires all parts of the plan and also checks
that identifiers are unique across all dimensions for each j. This check
covers the generated sequence. Chapter 2 justifies completeness of the
generator. `klasse2b.py` launches the class-two counters. For j = 1 the
working copy passes the saved GAP tables from `daten/wirkung/eich11b/p3_j1/`
and `daten/wirkung/n11b/` to the unchanged counters. The merge checks
smaller orders and every target row. At n = 11 it uses the newly computed
fixed point counts for that comparison.

The normal cases with calibration and a stored input for the reduction
to n = 10 took 11 minutes 41 seconds. The fixed point computation with
calibration took 4 minutes 6 seconds. The earlier construction for p = 3
took about 18 minutes with four to five threads, the separate run with
identifiers 19 minutes with four threads. These timings are for individual stages.

The log `lauf/neulauf.log` records timestamps and the name of the new
directory `lauf/neu-…/`. That directory contains the new counts in
`a.csv`, `b.csv`, `a11.csv` and `b11.csv`, together with sources, inputs, executables and
individual logs. The original results are preserved and used for
comparison. A successful short check removes its temporary directory.

## Files and limitations

- `programme/` contains the sources and verification scripts.
  `basisdateien.txt` lists the required files relative to `basis4096/`.
- `daten/` contains inputs and computation logs, `daten/eichung/`
  the smaller calibration orders and `daten/extern/` the catalogue.
  `ergebnisse/` contains the consolidated CSV tables.
- In the results, A, Bⱼ and Hⱼ denote the summands a₀, aⱼ and bⱼ.
  In the calibration files, the suffix of B or H gives the order 2ʲ
  of the cyclic target. For example, H2 there denotes b₁.
- In the working copy the rank counter uses checked signed 128-bit
  arithmetic. It stops on overflow or inexact division. Its counts
  are compared with the stored GMP computation.
- Both checks rely on the supplied lists of groups, automorphisms
  and conjugacy classes. They do not regenerate those inputs or the
  external calibration data. The full rerun repeats only the methods
  described above. It does not check n > 11 or formally verify the proofs.
