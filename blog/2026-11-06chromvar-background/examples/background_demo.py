"""Deterministic teaching example, NOT a chromVAR implementation. Python 3 stdlib."""
from pathlib import Path
import json
counts = [[40, 10], [40, 10], [10, 40], [10, 40]]
# Rows: motif peak, comparable control, two alternative peaks. Columns: cells.
depth = [sum(row[c] for row in counts) for c in range(2)]
grand_total = sum(depth)
expected = [[sum(row) / grand_total * d for d in depth] for row in counts]
raw = [[(o - e) / e for o, e in zip(row, exp)]
       for row, exp in zip(counts, expected)]
matched = [raw[0][c] - raw[1][c] for c in range(2)]
mismatched = [raw[0][c] - raw[2][c] for c in range(2)]
assert depth == [100, 100]
assert expected[0] == [25.0, 25.0]
assert matched == [0.0, 0.0]
assert all(abs(a-b)<1e-12 for a,b in zip(mismatched, [1.2,-1.2]))
results = dict(counts=counts, depth=depth, expected=expected,
               raw_deviations=raw, matched_corrected=matched,
               mismatched_corrected=mismatched)
Path(__file__).with_name('results.json').write_text(json.dumps(results, indent=2)+'\n')
print(json.dumps(results, indent=2))
# Original SVG teaching graphic: exact calculations, not experimental measurements.
parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 430" role="img" aria-label="Calculated deviations for a synthetic two-cell example">',
'<rect width="960" height="430" fill="#f4f7fb"/><g font-family="sans-serif" fill="#243447">',
'<text x="30" y="40" font-size="24">Same motif counts, different reference</text>',
'<text x="30" y="70" font-size="16">Synthetic counts: motif 40 / 10; expected 25 / 25; cell totals 100 / 100</text>']
for i,(label,vals) in enumerate([('Raw deviation',raw[0]),('Comparable control',matched),('Wrong control',mismatched)]):
    x=155+i*300
    parts.append(f'<text x="{x-110}" y="112" font-size="18">{label}</text>')
    parts.append(f'<path d="M{x-110} 245 H{x+110}" stroke="#718096"/>')
    for j,v in enumerate(vals):
        xx=x-70+j*85; h=abs(v)*90; y=245-h if v>=0 else 245
        parts.append(f'<rect x="{xx}" y="{y}" width="48" height="{max(h,2)}" fill="{["#087f8c","#d98045"][j]}"/>')
        yy=y-10 if v>=0 else y+h+22
        parts.append(f'<text x="{xx}" y="{yy}" font-size="18">{v:.1f}</text>')
        parts.append(f'<text x="{xx-3}" y="389" font-size="15">Cell {j+1}</text>')
parts.append('<text x="30" y="418" font-size="14">Deviation units, not Z-scores. Control choices are hand-selected to demonstrate the arithmetic.</text></g></svg>')
(Path(__file__).resolve().parent.parent/'figures'/'deviations.svg').write_text(''.join(parts))
