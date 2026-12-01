# Readable revision record

## Manuscript changes

- Added an opening plain-language Overview, a two-row Results-at-a-glance table, a transfer-comparison schematic, a bound plot, and a short proof sketch.
- Kept the headline theorem in the main text. Moved the exact transfer and operator-comparison development to Appendix A, the proof to Appendix B, and the numerical-enclosure and scope discussion to Appendix C.
- Updated the corresponding email to `davisrens@gmail.com` and placed the requested affiliation-confirmation comment immediately above the unchanged affiliation line.
- Added a three-sentence plain-language summary, the quantitative figure PNG, and a small results table at the top of `README.md`; the existing README content remains below it.

## Figures and sources

- `paper/figures/ceiling_schematic.pdf` and its PNG export: schematic of the transfer-by-transfer comparison. The envelope and result are sourced from `paper/main.tex`, `eq:envelope` and Theorem 1. Generator: `paper/figures/make_figures.py`.
- `paper/figures/coefficient_bound.pdf` and its PNG export: the exact upper-envelope formula derived from `paper/main.tex`, `eq:envelope` and Theorem 1, for `x = lambda (omega_D/E)^2` from `10^-3` through `10^3`; it uses the certified upper endpoint `0.0407176581` from `README.md`. The caption states that it plots the bound, not a measurement. The README PNG is 1275 pixels wide.

## Verbatim theorem-like statement check

Command:

```sh
python - <<'PY'
import re
import subprocess
from pathlib import Path

old = subprocess.check_output(["git", "show", "HEAD:paper/main.tex"], text=True)
new = Path("paper/main.tex").read_text(encoding="utf-8")
envs = r"theorem|lemma|proposition|corollary|conjecture"
pattern = re.compile(r"\\begin\{(" + envs + r")\}(.*?)\\end\{\1\}", re.S)

def extract(text):
    out = []
    for kind, body in pattern.findall(text):
        body = re.sub(r"\\(?:label|ref|eqref)\{[^}]*\}", "", body)
        body = re.sub(r"\s+", " ", body).strip()
        out.append((kind, body))
    return out

before, after = extract(old), extract(new)
print(f"theorem-like environments before: {len(before)}")
print(f"theorem-like environments after:  {len(after)}")
print("verbatim check:", "PASS" if before == after else "FAIL")
if before != after:
    print("before:", before)
    print("after:", after)
PY
```

Output:

```text
theorem-like environments before: 1
theorem-like environments after:  1
verbatim check: PASS
```

## Pages and PDF

- Before: 4 pages (`git show HEAD:paper/main.tex` built with Tectonic; the repository did not ship a PDF).
- After: 6 pages (`_readable/main.pdf`, untracked; built with Tectonic, zero undefined references).
- `_readable/main.pdf` SHA-256: `43e1602abeabcb50182988e749efdecadf4a675be4b24af3256bc346c8fe25dd`
- Both source figures and every page with a figure or table (pages 1--3) were rendered and visually inspected.
