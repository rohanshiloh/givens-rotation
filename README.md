# givens-rotation
The Givens Rotation - Turn One Plane, Leave the Rest Alone / QR, Streaming Regression and Eigenvalues in q/KDB+

Read it at **[rohanshiloh.github.io/givens-rotation](https://rohanshiloh.github.io/givens-rotation/)**.

| File | What it is |
|---|---|
| `givens.q` | The rotation, QR, packed storage, streaming least squares, Jacobi eigenvalues (`.gv`) |
| `dump.q` | The tests, one line each, PASS or FAIL |
| `fills.csv` | 2,000 synthetic fills for the labs |
| `mirror.py` | `givens.q` in NumPy; writes `fills.csv` |
| `index.html` | The paper |

```sh
cd ~/Code/givens-rotation
q dump.q          # 22/22 PASS, then timings
```

rohanshiloh@outlook.com
