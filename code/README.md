# Programs

Run each program from this folder. The saved output of each is in `../outputs/<name>.txt`. Every program stops
with an error if a check fails. The Python programs use exact integer or rational arithmetic; the two
JavaScript programs for size three use integer arithmetic with outward (directed) rounding at 70 binary digits.
The programs for size seven use exact integers (`size7_finite.js`, `size7_numerator.js`) and integer arithmetic
with outward rounding at 96 binary digits (`size7_exterior.js`); those for size eight are built the same way,
with 320 binary digits in `size8_exterior.js`.

| Program | Command | Time | What it checks | Supports |
|---|---|---|---|---|
| `sizes_one_two.py` | `python sizes_one_two.py` | 2 s | The 2 x 2 value -97/3072 and the 3 x 3 value -309313/20155392 at order two; 201 coefficients of the 2 x 2 case extracted a second way from the survival function; the inequality for k = 2 on all m <= n <= 50 and orders 2 to 100 (121,275 exact comparisons). | Section 2 (regression checks; the proof for k <= 2 is in the text) |
| `symbolic_identity.py` | `python symbolic_identity.py` | 15 s | The rational form of the size-three transform equals the result of the published recurrence, as an identity in m, n and t. Needs SymPy. | Section 3.1 |
| `finite_orders.py` | `python finite_orders.py` | 2 s | The inequality for k = 3 on the 276 rectangles 3 <= m <= n <= 25 and orders 2 to 110 (30,084 exact comparisons), and the integer tests behind the three tail thresholds (orders 24, 22 and 111). | Sections 3.2 and 4.1 |
| `interval_cover.js` | `node interval_cover.js` | 8 s | Interval certificate for k = 3, orders 2 to 23, on the region covering all n >= 26: 2,823 accepted boxes, depth at most 15. | Section 4.2 |
| `interval_cover_second.js` | `node interval_cover_second.js` | 26 s | A second, separately written interval certificate for the same region. It prints the number of accepted boxes and the largest depth, first for the rectangle (22115 18), then for the strip m = 3 (2 1). | Section 4.2 |
| `size7_finite.js` | `node size7_finite.js` | 36 min | Size seven, the 1,711 rectangles 7 <= m <= n <= 64: exact numerator, Schur-Cohn certificate of a zero-free disk, tail start, and all orders below the tail start by exact Newton sums. Prints the number of rectangles and the largest tail start with its rectangle, the bound numerator over 512 and the numerator degree (expected: 1711 and 997 at (7,7) with 504 and 21). | Section 5.3 |
| `size7_exterior.js` | `node size7_exterior.js` | 2 min 15 s | Size seven, n >= 64: recomputes the numerator symbolically and compares all 3,032 coefficients with `size7_numerator.js`; verifies the nested identity; interval certificate on the 57 segments and the square. Prints the number of accepted boxes, the largest depth and the largest tail start (expected: 1762, 14, 104). | Sections 5.1, 5.2 and 5.4 |
| `size7_numerator.js` | loaded by `size7_exterior.js` | - | A second, separately written exact computation of the size-seven numerator, in the variables m, n, t. | Section 5.1 |
| `size8_finite.js` | `node size8_finite.js` | several hours on one core | Size eight, the 1,653 rectangles 8 <= m <= n <= 64, as `size7_finite.js` (expected: 1653 and 2223 at (8,8) with 508 and 28). The saved output for this computation is that of `size8_finite_rows.js`. | Section 6 |
| `size8_finite_rows.js` | `node size8_finite_rows.js R Q` | 19 min for each of six processes | The same computation as `size8_finite.js`, with the same certificate function, restricted to the rows m with m mod Q = R, so that it can be split over several processes. It prints one line per row m (rectangles passed so far, largest tail start so far, seconds) and a last line with `done`. The saved output `size8_finite_rows.txt` holds the six runs R = 0, ..., 5 with Q = 6: every m from 8 to 64 occurs once, 1,653 rectangles pass, and the largest tail start is 2223 at (8,8) with 508 and 28. | Section 6 |
| `size8_exterior.js` | `node size8_exterior.js` | 19 min | Size eight, n >= 64: recomputes the numerator symbolically and compares all 7,183 coefficients with `size8_numerator.js`; verifies the nested identity; interval certificate on the 248 segments and the square (expected: 4933, 10, 140). | Section 6 |
| `size8_numerator.js` | loaded by `size8_exterior.js` | - | A second, separately written exact computation of the size-eight numerator, in the variables m, n, t. | Section 6 |

The times were measured on one machine. The JavaScript programs were run with the Node.js 24 runtime.
