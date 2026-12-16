# Results

`results.csv` and `deltas.csv` are written to `boltz2_work/` by
`collect_results.py`, which is gitignored along with the rest of the run. Copy
them here to publish them:

```bash
python boltz2/collect_results.py --work boltz2_work --out boltz2_out
cp boltz2_work/results.csv boltz2_work/deltas.csv results/
git add results/ && git commit -m "Add run results" && git push
```

Only these two CSVs belong in the repository. The predicted structures under
`boltz2_out/` are tens of gigabytes and stay on the machine that produced them.

| File | One row per | Key columns |
|---|---|---|
| `results.csv` | completed job | `job`, `gene`, `variant`, `drug`, `affinity_pred_value`, `affinity_probability_binary`, `affinity_kcal_per_mol` |
| `deltas.csv` | (gene, mutant, drug) | `delta_pred`, the mutant's value minus its wild type's |

`affinity_pred_value` is log₁₀(IC50 µM), so lower is tighter and a negative
`delta_pred` means the mutant is predicted to bind more tightly than the wild
type.

One thing to check before pushing: `results.csv` has a `model` column holding the
path to each predicted structure. If `--out` was given as an absolute path, those
rows carry the directory layout of the machine that ran it, username included,
into a public repository. Run `collect_results.py` with relative paths, or drop
the column:

```bash
python -c "
import csv, sys
rows = list(csv.DictReader(open('results/results.csv')))
cols = [c for c in rows[0] if c != 'model']
w = csv.DictWriter(open('results/results.csv', 'w', newline=''), fieldnames=cols)
w.writeheader()
w.writerows({c: r[c] for c in cols} for r in rows)
"
```
