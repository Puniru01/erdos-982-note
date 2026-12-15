# Reproducing the finite exclusions

[Mathematical argument](../03-Orders-18-to-21/FiniteOrders.pdf) · [TeX](../03-Orders-18-to-21/FiniteOrders.tex) · [Case and digest table](cases.json) · [Driver](verify.py)

The order-18 calculation rules out eight or fewer distances at **every** vertex. The order-20 calculation rules out nine or fewer at every vertex. Deleting a vertex gives the corresponding odd-order lower bounds. Regular polygons give all four upper bounds. The mathematical reduction is needed in addition to the computational checks.

## Requirements and data

Run the commands below from this `certificates` directory. Use Python 3.11 or newer with the standard `lzma` and `gzip` modules and with assertions enabled. Use a C++17 compiler accepting `-O3 -std=c++17`, such as GCC, Clang or Zig C++. No external Python packages, solver, network access during replay, or C++ compression libraries are required. The compiler and its standard library must already be installed.

Keep these two release assets in one directory. Leave them compressed. Each order can be checked separately with its own archive.

| File | Bytes | SHA-256 |
|---|---:|---|
| `order18-lrat.tar.xz` | 202,530,064 | `1689dc0fc88fa75f83b567bc83d2d9211aec6ed0d20d0a9aa76ad9aa64623e71` |
| `order20-brup.zip` | 476,234,076 | `46db0cbade475391dbd7868ab2e2642fb9f9f16fdb6c0f2225b17c213d8e7823` |

Use `--assets PATH` to specify their directory. In the complete offline distribution the path is `../../release-assets`, as in the examples. In a standalone checkout, put the two downloads in `certificates/assets/` and omit `--assets`, or adjust the path. The asset hashes are also in `cases.json`.

The driver processes one domain at a time. The largest decompressed order-18 proof takes 252,429,903 bytes. For the largest order-20 case the intermediate gzip file and binary proof together take 447,444,262 bytes. Reserve additional temporary storage for compilation and the compiler cache. A full replay can take many hours. Start with the sample. The case `E776-221` alone contains 4,165,771 RUP additions.

## Run

The first command needs only Python. The second regenerates all 25 formulas without opening a proof archive. The third runs a short proof from each order using both order-20 implementations.

~~~sh
python -B verify.py --coverage
python -B verify.py --formulas
python -B verify.py --assets ../../release-assets --sample --checker both
~~~

A complete replay with the default order-20 checker and a separate run of the second checker are as follows.

~~~sh
python -B verify.py --assets ../../release-assets
python -B verify.py --assets ../../release-assets --order 20 --checker full
~~~

The first run should end in `PASS 25 of 25 domains replayed. Geometry must be checked separately.` The second should report `18 of 25` because it selects order 20 alone. As a single command, `python -B verify.py --assets ../../release-assets --checker both` checks all 25 domains and runs both order-20 checkers.

For a partial replay, pass `--order 18`, `--order 20` or repeat `--case`. The sample selects `882` and `E992`. To replay individual cases, for example, run

~~~sh
python -B verify.py --assets ../../release-assets --case 666 --case E875-321
python -B verify.py --assets ../../release-assets --case E776-221 --checker both
~~~

Use `--cxx g++`, `--cxx clang++`, or `--cxx zig` to select the compiler. The default is `CXX` if set, otherwise `c++`. Pass an executable name or path without flags. If the system temporary directory prevents execution, supply a private writable working directory with `--scratch`. Here is a Windows example for a Zig installation on the executable search path.

~~~powershell
python -B verify.py --assets ../../release-assets --cxx zig --scratch ../../scratch --sample --checker both
~~~

Errors terminate the run with a nonzero exit status. To resume, use the printed `PASS` lines to determine which cases have finished, then pass the remaining names to `--case`. Separate runs can share the read-only proof archives. Preserve the original file bytes when copying the code.

## What the checks establish

| Stage | Operation | Limit |
|---|---|---|
| Coverage | [verify.py](verify.py) enumerates all 364 order-18 arc and side types. [domains.py](domains.py) maps 468 order-20 types to 84 normalized types and 18 proof domains. | This enumerates discrete possibilities. Some need not be realizable. |
| Input | Regenerate the ordered DIMACS clauses. Compare the settings, counts and SHA-256 values to [cases.json](cases.json). Check the 18 order-20 [source digests](order20/models.sha256). | The proof that every counterexample gives a satisfying assignment is geometric. |
| Binding | Check the selected archive, its member names and each selected member's size and digest. The order-20 ZIP stores 18 individually compressed `.brup.gz` files. | A digest identifies the data relative to the supplied table. |
| Order 18 | [rank.cpp](order18/rank.cpp) builds the seven rank formulas, checks a regular polygon at budget nine, and replays 1,456,489 positive-hint LRAT additions at budget eight. | Only `666` uses the support-side order $AB\ge BC\ge CA$. |
| Order 20 | [check.cpp](order20/check.cpp) uses mutable watched clauses. [full.cpp](order20/full.cpp) scans immutable clause bodies before a unit inference. Each checks the same 13,999,814 RUP additions at budget nine. | Both consume the same proofs and share the [geometry modules](order20/Main/). The two executions check the logical deductions independently of the search solver. |

Each order-20 program first runs a valid example and six negative tests. The proof records select a subset of clauses by one-based index, so clause order matters. A contradiction from the selected clauses implies a contradiction from the whole input. Python handles decompression. Both programs read binary records through [trace_input.hpp](order20/trace_input.hpp) and require the final empty clause at the end of the proof. At order 18, gaps in addition identifiers represent original clauses in generation order. See Section 5 of the paper for both formats and the soundness invariant.

## Recorded checks for this distribution

The [validation record](local_validation.json) separates the original runs from the tests of the packaged code. Each row below counts proof domains. The two order-20 columns overlap.

| Run | Order 18 | Order 20, `check` | Order 20, `full` |
|---|---|---|---|
| Archived order-20 production and audit logs | — | 18/18 | 18/18 |
| Local replay of the packaged checks | 7/7 | 13/18 | 11/18 |

The local order-20 reruns were deliberately stopped. All 11 cases completed by `full` were also completed by `check`. An interrupted case has no verdict from that run. The original logs were matched to the case table using domain names, input hashes, proof statistics and the trace hashes in the audit logs. The packaged order-20 programs retain the original inference routines and use Python for decompression.

A separate test of the unpacked distribution regenerated all 25 formula digests and replayed the two samples. Both order-20 checkers accepted `E992`. These samples are already represented in the local counts. Regenerating a formula checks the input, while replay checks the deductions from that input.

## Optional geometric control

From this directory, run `python -B order20/regular_control.py`. The
[control](order20/regular_control.py) uses the same support type as
`E776-221`, with the true budget of ten at the regular 20-gon.
It constructs an explicit assignment with 68,656 variables and checks
all 1,532,221 clauses. The formula and witness must match the recorded
hashes. This tests a realizable input at the higher budget. It supplies
no exclusion at budget nine. No release assets or C++ compiler are
needed for this test.

## Where to compare mathematics and code

| Mathematical step | Source |
|---|---|
| Enclosing disk, monotone caps, crossing inequalities | Sections 2–3 and [order18/rank.cpp](order18/rank.cpp) |
| Tie orders, restrictions on the support sides, common and extended parameters | Sections 4.1–4.3, [domains.py](domains.py) and [cases.json](cases.json) |
| Ranks and records, middle occurrences, endpoint and angle tests | Appendix A and the blocks of [children.py](order20/Main/children.py) |
| Altitudes, increasing lists and budgets | Appendices A–B, [bands.py](order20/Main/bands.py) and [relays.py](order20/Main/relays.py) |
| Compatible selections after deleting a contact | Appendix A.7 and Appendix D.3–D.4, [children.py](order20/Main/children.py) and [deletion_orders.py](order20/Main/deletion_orders.py) |
| Extra implications for the eleven extended inputs | Appendices C–D, [tilt.py](order20/Main/tilt.py), [six.py](order20/Main/six.py), [turns.py](order20/Main/turns.py) and [physical_order.py](order20/Main/physical_order.py) |

The order-20 generator uses only the options specified in the paper and the table. Other module functions play no role in this calculation. Neither proof replay nor a checksum supplies external peer review or a proof-assistant verification.
