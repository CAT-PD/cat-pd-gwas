#!/usr/bin/env python3
# Checks a completed manual NeuN+ Hi-C browser review (form from 10_make_hic_manual_review_template.py):
# all required columns present, one row per donor (4 rows), and no empty fields.
from pathlib import Path
import argparse
import pandas as pd

REQUIRED = [
    'Dataset', 'Accession', 'Assembly', 'Coordinates_reviewed',
    'Displayed_resolution', 'Loop_track_enabled', 'ETNK1_promoter_contact',
    'Assessment', 'Reviewer', 'Review_date', 'Screenshot_or_PDF'
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--review-tsv', required=True)
    args = ap.parse_args()

    path = Path(args.review_tsv)
    df = pd.read_csv(path, sep='\t', dtype=str).fillna('')
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f'Missing columns: {missing}')
    if len(df) != 4:
        raise ValueError(f'Expected 4 donor rows, observed {len(df)}')

    incomplete = df[REQUIRED].eq('').any(axis=1)
    if incomplete.any():
        raise ValueError('Manual review is incomplete:\n' + df.loc[incomplete, REQUIRED].to_string(index=False))

    allowed = {'Yes', 'No', 'Uncertain'}
    bad = set(df['ETNK1_promoter_contact']) - allowed
    if bad:
        raise ValueError(f'Invalid ETNK1_promoter_contact values: {bad}')

    print('Manual review record is structurally complete.')
    print(df[['Dataset', 'ETNK1_promoter_contact', 'Reviewer', 'Review_date']].to_string(index=False))


if __name__ == '__main__':
    main()
