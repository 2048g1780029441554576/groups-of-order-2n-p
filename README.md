# The Groups of Order 2ⁿ·p

The number of groups of order `2^n * p`, up to isomorphism, for **every odd prime p** and every exponent **n ≤ 11**. The number for order 4096, on which the proof builds, is included as well.

**Three related projects:** [Order 2048, with Lean proof](https://github.com/2048g1780029441554576/groups-of-order-2048) · **Orders 2ⁿ·p and 4096** (this one) · [Order 8192, formulas and further orders](https://github.com/2048g1780029441554576/groups-of-order-8192-and-formulas)

| Order | Number of groups |
|---|---:|
| 3072 = 2¹⁰·3 | **3,183,693,114,638** |
| 5120 = 2¹⁰·5 | 3,184,112,939,682 |
| 7168 = 2¹⁰·7 | 3,183,684,628,666 |
| 6144 = 2¹¹·3 | **214,600,161,159,712,839** |
| 10240 = 2¹¹·5 | 214,603,302,422,978,760 |
| 14336 = 2¹¹·7 | 214,600,156,418,170,113 |
| 4096 = 2¹² | **1,058,184,632,723,559,329,137** |

**How this was made:** The proof, the programs and the texts were produced almost entirely by AI systems under human direction. No mathematician has reviewed them yet.

**What this is based on:** Unlike our result for [order 2048](https://github.com/2048g1780029441554576/groups-of-order-2048), these numbers are **not** formally verified in Lean. They rest on written proofs and on computer calculations.
- For n = 10 and n = 11, the number of 2-groups agrees with the published value for order 1024 and with our Lean proof for order 2048. All other contributions were computed in two separate ways. The proof states which inputs these ways share.
- For n ≤ 9, all 11,163 totals we compared agree with a public table of known group numbers.

**Overview of all three repositories:** [Methods and guide to the proofs](https://github.com/2048g1780029441554576/groups-of-order-8192-and-formulas/blob/main/docs/en/Methods_and_guide_to_the_proofs_EN.pdf) (results, main ideas, where to find each proof).

## Where to find what
| | English | Deutsch |
|---|---|---|
| **Orders 2ⁿ·p** (start here) | [`Proof_Groups_2_to_n_times_p_EN.pdf`](docs/en/Proof_Groups_2_to_n_times_p_EN.pdf) (73 pages) | [`Beweis_Gruppen_2hoch_n_mal_p_DE.pdf`](docs/de/Beweis_Gruppen_2hoch_n_mal_p_DE.pdf) (74 Seiten) |
| **Order 4096** (used by the proof above) | [`Proof_Groups_4096_EN.pdf`](docs/en/Proof_Groups_4096_EN.pdf) (105 pages) | [`Beweis_Gruppen_4096_DE.pdf`](docs/de/Beweis_Gruppen_4096_DE.pdf) (109 Seiten) |
| **Order 2048** | [separate repository](https://github.com/2048g1780029441554576/groups-of-order-2048), with the Lean proof | [eigenes Projekt](https://github.com/2048g1780029441554576/groups-of-order-2048), mit dem Lean-Beweis |

| Folder | Contents |
|---|---|
| [`programme/`](programme) | All programs for 2ⁿ·p, with a [guide to checking the results](programme/README.md) |
| [`ergebnisse/`](ergebnisse) | Result tables, one line per profile |
| [Releases](https://github.com/2048g1780029441554576/groups-of-order-2n-p/releases) | Complete packages with programs, inputs and logs: `Gruppen_2hoch_n_mal_p_bis_n11.zip` (179 MB) for 2ⁿ·p and `Gruppen_4096_Alle_Unterlagen.zip` (48 MB) for order 4096 |

**Found an error or have a question?** Please open an [issue](https://github.com/2048g1780029441554576/groups-of-order-2n-p/issues). Short hints are welcome, too.

## Compute a number yourself
```bash
python3 programme/anzahl.py 11 3     # order 2^11 * 3 = 6144
```
This prints the contributions and their sum from the confirmed tables. It needs only Python 3.

## Check the calculations
Download a package from the [Releases](https://github.com/2048g1780029441554576/groups-of-order-2n-p/releases) page and unpack it, then on Linux:
```bash
cd 2_Projekt
bash programme/nachpruefen.sh          # short check, about 15 seconds (4096: about a minute)
bash programme/nachpruefen.sh --neu    # complete recalculation, about 40 minutes
```
Both packages work the same way. The checks need the data files from the packages. They cannot be run from this repository alone.

## License
Everything in this repository and in its releases is available under the [Apache License 2.0](LICENSE).
