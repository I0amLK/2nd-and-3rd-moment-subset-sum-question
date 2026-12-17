# 2nd and 3rd Moment Subset-Sum Question

This repository reproduces the finite computations in *The second and third
moment subset sums over finite fields with applications to coding theory*.
Both checks use subsets of the full field, including zero as an eligible element.

## Run the checks

From the repository root, run these commands with Python 3.8 or later
(tested with Python 3.12). No third-party packages or Magma are needed.

```sh
python3 verify_q13.py
python3 verify_mc.py
```

| Check | What it verifies | Expected coverage |
| --- | --- | --- |
| Second moment | Enumerates all subsets of sizes $k=4,5,6$ in $\mathbb F_{13}$ and checks that every pair $(\sum x,\sum x^2)$ occurs for each size. | 169 targets for each $k$; minimum counts 3, 3, and 6. |
| Third moment, (MC) | Checks that every triple $(\sum x,\sum x^2,\sum x^3)$ occurs for each prime power $19\le q\le178$ of characteristic $p\ge5$ and each $6\le k\le\lfloor q/2\rfloor$. | 38 fields and 1,550 pairs $(q,k)$. |

The second-moment check is direct enumeration. The third-moment check uses
exact finite-field arithmetic and bitset reachability, including over the
extension fields in (MC). It prints the defining polynomial for each extension
field as a coefficient tuple, with the constant coefficient first. A missing
target causes a nonzero exit status.

To check just one field in (MC), run `python3 verify_mc.py --field 125`.
The complementary subset sizes need not be checked separately: the moments of
orders 1 through 3 of the full field are zero, so taking a complement negates
the target tuple. These scripts do not check the analytic bounds in the paper.

## Archived and independent checks

The six original scripts are preserved in [`extra/`](extra/). They are not required to reproduce the two checks above.

[`extra/independent_audit/`](extra/independent_audit/) contains a separate NumPy implementation from the independent audit. It checks (MC) and also writes enumeration counts for the three q = 13 cases and four zero-target boundary examples. Its final `PASS` concerns (MC) only; the enumeration counts are in `small_enumerations.json`.

With Python 3.11 or later, run the optional audit from the repository root:

```sh
python3 -m pip install -r extra/independent_audit/requirements.txt
python3 extra/independent_audit/verify.py --output audit_results
```

The run writes `all_fields.jsonl` and `small_enumerations.json` to the output directory. The audit is not needed for the standard-library scripts at the repository root.
