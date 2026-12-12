"""item 24: analysis/item17_stray_joins.py and item17_verdicts.py unchanged, with the lab slides' folder
pointed at this PC's copy (the scripts name the training PC's C: path).

    python run24.py joins|verdicts <args of the script>
"""
import re
import sys
import types
from pathlib import Path

REPO = Path(__file__).resolve().parents[1] / "analysis"
sys.path.insert(0, str(REPO))

# The paper environment has no PySide6, and item17_stray_joins imports the atlas window only for OVERVIEW_PX: the
# constant is read from the commit's own atlaswindow.py and given through a stand-in module.
import fathomscan  # noqa: E402

_src = (Path(fathomscan.__file__).parent / "atlaswindow.py").read_text(encoding="utf-8")
_aw = types.ModuleType("fathomscan.atlaswindow")
_aw.OVERVIEW_PX = int(re.search(r"^OVERVIEW_PX\s*=\s*(\d+)", _src, re.M).group(1))
sys.modules["fathomscan.atlaswindow"] = _aw
print("fathomscan", fathomscan.__file__, "OVERVIEW_PX", _aw.OVERVIEW_PX, flush=True)

import item11_grouping as I11  # noqa: E402

I11.SLIDES = Path(r"<root>\work\req13\slides_for_model")
what = sys.argv.pop(1)
if what == "joins":
    import item17_stray_joins as M
    M.SLIDES = I11.SLIDES
    M.main(*sys.argv[1:])
else:
    import item17_verdicts as V
    V.SLIDES = I11.SLIDES
    V.main(*sys.argv[1:3])
