"""python run.py            use the saved data in data/raw/
python run.py --refresh  download fresh data first (about 2 minutes)"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))
import analyse, config, fetch, figures, report  # noqa: E402,E401

if "--refresh" in sys.argv or not (config.RAW / "manifest.json").exists():
    fetch.fetch_all()
t, cov, sens, s = analyse.main()
figures.ancestry_figure(t, analyse.UNSETTLED)
report.write(t, cov, sens, s, analyse.UNSETTLED)
print("Done. Open report.md, then results/review_sheet.csv")
