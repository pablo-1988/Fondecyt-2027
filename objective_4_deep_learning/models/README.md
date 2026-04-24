# Trained Models

Model weight files (`.pt`) are excluded from this repository due to file size.

Upon publication, trained models will be made available at:
- Zenodo: [DOI TBD]
- Figshare: [DOI TBD]

## Model Files

| File | Description |
|------|-------------|
| `best_model.pt` | Best-performing fold from 5-fold CV |
| `model_fold1.pt` – `model_fold5.pt` | Individual fold checkpoints |

## Download

```bash
# After publication (replace DOI with actual)
wget -q "https://zenodo.org/record/[DOI]/files/best_model.pt" -O models/best_model.pt
```
