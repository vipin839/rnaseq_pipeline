# Verification results

Environment: WSL2 (kernel 6.6.87.2), Ubuntu 24.04, Python 3.12.3, 12 cores, 15 GB memory, 2026-12-31

Tests run: 714 (714 passed, 0 failed, 0 skipped). The reads are simulated with known truth; programs are the real ones unless a test simulates a failure of one.

Written by `tests/verification_table.py`; the tests behind each cell are in `tests/verification_matrix.yaml`, the details (test IDs, durations) in `verification_results.json`.

| Step | success | invalid input | missing or damaged result | silent failure | process failure | clean resume | interruption | changed input or option | forced rerun | unrelated work |
|---|---|---|---|---|---|---|---|---|---|---|
| data_acquired | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| fastq_verified | pass | pass | pass | – | – | pass | pass | pass | pass | pass |
| raw_qc_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| quality_assessed | pass | pass | pass | – | – | pass | pass | pass | pass | pass |
| trimming_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| reference_ready | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| alignment_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| bam_qc_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| strandedness_determined | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| stringtie_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| featurecounts_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| count_matrix_completed | pass | pass | pass | – | pass | pass | pass | pass | pass | pass |
| design_confirmed | pass | pass | pass | – | pass | pass | – | pass | pass | pass |
| deseq2_completed | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| report_generated | pass | pass | pass | – | pass | pass | pass | pass | pass | pass |

What each column means:

* **success**: the step finishes and its result agrees with the known truth or with an independent count
* **invalid input**: unusable input is refused with an explanation
* **missing or damaged result**: a result that is missing, cut short or changed is not accepted, although a record exists
* **silent failure**: the program ends without an error but writes nothing
* **process failure**: the program ends with an error
* **clean resume**: opened again, nothing is repeated and nothing changes
* **interruption**: stopped while the program runs; the next run gives the same results as an undisturbed one
* **changed input or option**: the step, and only what follows from it, is repeated
* **forced rerun**: repeated on request although it is valid; the results stay the same
* **unrelated work**: records of the steps before stay untouched

Not applicable (–):

* fastq_verified, silent failure: no external program; the check runs inside this program
* fastq_verified, process failure: no external program; a failing check is the case 'invalid input'
* quality_assessed, silent failure: no external program
* quality_assessed, process failure: no external program
* count_matrix_completed, silent failure: no external program
* design_confirmed, silent failure: no result is computed; R only checks the design
* design_confirmed, interruption: a question; ending the program there is covered by the records written only after 'confirm'
* report_generated, silent failure: no external program
