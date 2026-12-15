"""
Batch entry point to process all subjects (S01-S30) sequentially or selectively
while parallelizing speeds within each subject, and producing a master QC table.
"""

import argparse
import os
import sys
import pandas as pd

PKG_ROOT = os.path.dirname(os.path.abspath(__file__))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from config import DATA_ROOT, RESULTS_ROOT
from run_subject import run_subject


def main():
    parser = argparse.ArgumentParser(description="Batch run OpenSim 4.6 pipeline across subjects.")
    parser.add_argument('--subjects', nargs='*', default=None, help="Optional subset, e.g. S01 S02 S26")
    parser.add_argument('--workers', type=int, default=5)
    args = parser.parse_args()

    all_subs = sorted(
        d for d in os.listdir(DATA_ROOT)
        if os.path.isdir(os.path.join(DATA_ROOT, d)) and d.startswith('S') and d[1:].isdigit()
    )
    targets = args.subjects if args.subjects else all_subs

    master_chk = []
    failures = []
    for sid in targets:
        print(f"\n==================== Processing {sid} ====================")
        try:
            run_subject(sid, max_workers=args.workers)
            chk_path = os.path.join(RESULTS_ROOT, sid, "Summary", f"{sid}_OpenSim_Checklist_Report.csv")
            if os.path.exists(chk_path):
                df = pd.read_csv(chk_path)
                df.insert(0, 'subject', sid)
                master_chk.append(df)
        except Exception as e:
            print(f"[ERROR] {sid}: {e}")
            failures.append({'subject': sid, 'error': str(e)})

    if master_chk:
        pd.concat(master_chk, ignore_index=True).to_csv(
            os.path.join(RESULTS_ROOT, "All_Subjects_Checklist_Summary.csv"), index=False
        )
    if failures:
        pd.DataFrame(failures).to_csv(os.path.join(RESULTS_ROOT, "Batch_Failures.csv"), index=False)


if __name__ == '__main__':
    main()
