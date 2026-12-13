from pathlib import Path

import typst

Path("output/pdf").mkdir(parents=True, exist_ok=True)
try:
    typst.compile("paper.typ", output="output/pdf/R54.pdf")
except typst.TypstError as e:
    print(e.diagnostic)
    raise
