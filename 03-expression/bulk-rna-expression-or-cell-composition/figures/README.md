# Dark-Plate Scientific Figures

Both figures are rendered programmatically from staged CSV files using `lixfig.py` and `render_figures.py` on Lixiviant's `#060607` dark plate with static Inter and Source Serif 4 fonts. Each JSON sidecar records exact PNG/SVG SHA-256 hashes, input CSV SHA-256 hashes, and an empty layout audit (`audit: []`).

## Files

- `bulk-expression-composition-hero.png` / `.svg` / `.json` (1600×900): Two-panel hero figure showing 4-donor `GSE107011` constructed mixtures (`results/profiles.csv`) and the fixed-baseline `TIL10` inversion curve (`pilot/signature.csv`, `pilot/sprint_mixtures.csv`).
- `bulk-expression-paired-change.png` / `.svg` / `.json` (1600×900): Two-panel paired-change sensitivity figure (`pilot/signature.csv`, `new_checks/paired_change.csv`) contrasting unconstrained share pairs on 7–13% versus 27–33% against adding a 17–23 percentage point paired gain bound.
- `render_figures.py`: Reproducible Matplotlib script reading solely from staged CSVs with zero hardcoded plotted literals.
- `lixfig.py`: Lixiviant dark-plate layout, typography, palette, and collision-audit helper.
- `Captions.md`: Verbatim titles, captions, and screen-reader alt text synchronized across all publication surfaces.

## Regeneration

Point `LIXIVIANT_FONT_DIR` to a folder containing static `Inter-*.ttf` and `SourceSerif4-Regular.ttf` files, then run from the companion root:

```sh
python -B figures/render_figures.py
```

## Accessible Alt-Text

### `bulk-expression-composition-hero.png`

Two panels on constructed immune mixtures. Left: in 4 GSE107011 donors, bulk CD8A rises 1.95x-2.06x (71.8-95.1 to 147.9-188.5 TPM) despite -25% within CD8 (10% to 30% CD8 RNA). Right: TIL10 curve crosses 1.000x at 22.47% CD8 RNA (1.123x at 20%, 0.750x at 30%); +/-2 pp bounds decrease (0.563-0.963x) while +/-3 pp spans 1 (0.478-1.082x).

### `bulk-expression-paired-change.png`

Two panels on the TIL10 CD8A example (7-13% start, 27-33% end CD8 RNA; no-change line w1 = 2.2472 w0). Left: unconstrained share pairs fit both directions, from 13% to 27% (+8.16% higher) to 7% to 33% (52.20% lower; center 10% to 30% is 25% lower). Right: requiring a 17-23 pp paired gain cuts off both extreme corners so every remaining pair lies above the line (13% to 30% is 0.9739x, -2.61%).
