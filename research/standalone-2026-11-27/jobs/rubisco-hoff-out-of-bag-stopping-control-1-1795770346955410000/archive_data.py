"""Load the released HOFF pool and archived round tables."""
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / 'sources/version3.zip'
TARGET = 'hoff_delta_O2_minus_N2'
CONSTRAINT = 'hoff_fitness_N2'
TRACE_DIRS = ('results/results_active_learning_pubready',
              'code/AI_CHEM_code/results_active_learning_pubready_xgb')


def archive_data():
    with ZipFile(ARCHIVE) as archive:
        def load(suffix):
            names = [name for name in archive.namelist() if name.endswith('/' + suffix)]
            assert len(names) == 1, suffix
            return list(csv.DictReader(io.StringIO(archive.read(names[0]).decode())))

        inputs = load('rubisco_datasets_embed_input.csv')
        merged = {row['variant_id']: row for row in load('rubisco_datasets_merged.csv')}
        rows = [merged[row['variant_id']] for row in inputs if row['variant_id'] in merged]
        rows = [r for r in rows if r['dataset_id'] == 'HOFF' and r['has_stop'] == 'False'
                and r[TARGET] and r[CONSTRAINT]]
        assert len({r['variant_id'] for r in rows}) == len(rows)
        raw = np.array([[float(r[TARGET]), float(r[CONSTRAINT])] for r in rows])
        finite = np.isfinite(raw).all(axis=1)
        rows = [r for r, valid in zip(rows, finite) if valid]
        raw = raw[finite]
        limit = float(np.median(raw[[r['n_mut'] == '0' for r in rows], 1]) - .1)
        traces = [load(path + '/active_learning_rounds.csv') for path in TRACE_DIRS]
    return rows, raw.astype(np.float32), limit, traces
