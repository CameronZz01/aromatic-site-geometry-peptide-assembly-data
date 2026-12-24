#!/usr/bin/env python3
"""Reference table of geometry cells from the twelve unrestrained parent runs."""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import read_intervention as ri


def main():
    out = ri.REFERENCE
    if out.exists():
        sys.exit('REFUSED: %s exists; a changed definition needs a new file name and a new pin' % out)
    H, R = ri.registered_modules()
    per_run, worst = ri.reference_cells_of_parents(np, H, R)
    doc = dict(schema='ci-reference-cells-v1', status='CANDIDATE: not fixed by ROOT; made from registered, unblinded C arrays under design v0.4 section 8',
               source=dict(registered_reading='PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json',
                           registered_reading_sha256=ri.sha(ri.C_PACK / 'DEPLOY/READ_C_AA/readout_AA/RESULTS.json'), registered_programs=ri.REGISTERED,
                           builder_sha256=ri.sha(__file__)),
               record='(time point of the static window, one WFD, one WDF) with a non-zero contact mask; the full registered pool of the window',
               cell='0 = below 0.30 nm; 1..24 = 0.05-nm cells from 0.30 nm; 25 = 1.50 nm and above; by the ring-centre distance of the WFD of the record',
               edges_nm=ri.EDGES, min_cell_records=ri.MIN_CELL_RECORDS, windows_ps={w: list(ri.WINDOWS[w]) for w in ri.REGISTERED_WINDOWS},
               largest_difference_from_registered_delta=worst, runs=per_run, configurations=ri.reference_responses(np, per_run))
    out.parent.mkdir(exist_ok=True)
    with out.open('x') as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
        fh.write('\n')
    print('written', out.name, ri.sha(out), '| largest difference from the registered Delta: %.1e' % worst)
    for c in ri.CONFIGS:
        for w in ri.REGISTERED_WINDOWS:
            g = doc['configurations'][c][w]
            print(c, w, 'supported cells:', ', '.join(g['supported_cell_labels_nm']), '| record share in them: %.4f to %.4f' % (min(g['record_share_in_supported_cells']), max(g['record_share_in_supported_cells'])))


if __name__ == '__main__':
    main()
