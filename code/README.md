# Programs

Run each program from this folder. The saved output of each is in `../outputs/<name>.txt`. Every program stops
with an error if a check fails. The Python programs use exact integer or rational arithmetic; the two
JavaScript programs use integer arithmetic with outward (directed) rounding at 70 binary digits.

| Program | Command | Time | What it checks | Supports |
|---|---|---|---|---|
| `sizes_one_two.py` | `python sizes_one_two.py` | 2 s | The 2 x 2 value -97/3072 and the 3 x 3 value -309313/20155392 at order two; 201 coefficients of the 2 x 2 case extracted a second way from the survival function; the inequality for k = 2 on all m <= n <= 50 and orders 2 to 100 (121,275 exact comparisons). | Section 2 (regression checks; the proof for k <= 2 is in the text) |
| `symbolic_identity.py` | `python symbolic_identity.py` | 15 s | The rational form of the size-three transform equals the result of the published recurrence, as an identity in m, n and t. Needs SymPy. | Section 3.1 |
| `finite_orders.py` | `python finite_orders.py` | 2 s | The inequality for k = 3 on the 276 rectangles 3 <= m <= n <= 25 and orders 2 to 110 (30,084 exact comparisons), and the integer tests behind the three tail thresholds (orders 24, 22 and 111). | Sections 3.2 and 4.1 |
| `interval_cover.js` | `node interval_cover.js` | 8 s | Interval certificate for k = 3, orders 2 to 23, on the region covering all n >= 26: 2,823 accepted boxes, depth at most 15. | Section 4.2 |
| `interval_cover_second.js` | `node interval_cover_second.js` | 26 s | A second, separately written interval certificate for the same region. It prints the number of accepted boxes and the largest depth, first for the rectangle (22115 18), then for the strip m = 3 (2 1). | Section 4.2 |

The times were measured on one machine. The two JavaScript programs were run with the Node.js 24 runtime.
