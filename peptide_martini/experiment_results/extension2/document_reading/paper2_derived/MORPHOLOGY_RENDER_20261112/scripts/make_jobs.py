#!/usr/bin/env python3
"""Scenes and render jobs of the first gallery (organisation arms from the nodes).

  python3 -I -B make_jobs.py      builds the scenes (PDB + json) and writes ../jobs_batch1.json for render_scene.py
End states: every run at 349.5 ns, in the box and with components made whole. Time series: one start per arm at
0, 2, 10, 50, 150.5 and 349.5 ns, components made whole.
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_scenes as B

W = Path(__file__).resolve().parents[1]
ARMS = [('KWW', 'slo', ('A', 'H', 'HPRIME', 'OFF'), None), ('WKW', 'slo', ('A', 'OFF'), 'm3'),
        ('WFD', 'r', ('A', 'H', 'HPRIME', 'OFF'), 'bj1'), ('WDF', 'r', ('A', 'OFF'), 'bj1'),
        ('KFF', 'saz', ('A', 'H', 'OFF'), None), ('FKF', 'saz', ('A', 'OFF'), 'bj1'), ('FFK', 'saz', ('A', 'H', 'OFF'), None)]
SERIES_START = {'KWW': 2, 'WKW': 1, 'WFD': 2, 'WDF': 1, 'KFF': 2, 'FKF': 1, 'FFK': 3}
SERIES_TIMES = [0, 2000, 10000, 50000, 150500, 349500]


def node_of(seq, arm, default):
    if seq == 'KWW':
        return 'xb3n' if arm in ('H', 'HPRIME') else 'm3'
    return default or ('bj2' if arm == 'H' else 'bj1')


def main():
    scenes, jobs, metas = W / 'scenes', [], {}
    for seq, tag, arms, default in ARMS:
        for arm in arms:
            node = node_of(seq, arm, default)
            for k in (1, 2, 3):
                run = '%s_%s%d_%s' % (seq, tag, k, arm)
                times = [349500] + ([t for t in SERIES_TIMES if t != 349500] if k == SERIES_START[seq] else [])
                for t in times:
                    name = '%s_t%07d' % (run, t)
                    if not (scenes / (name + '.json')).exists():
                        B.scene(node, run, t, scenes)
                    metas[name] = json.loads((scenes / (name + '.json')).read_text())
                    jobs.append({'pdb': str(scenes / (name + '_whole.pdb')), 'png': str(W / 'png/whole' / (name + '.png')), 'size': 1200})
                    if t == 349500:
                        jobs.append({'pdb': str(scenes / (name + '.pdb')), 'png': str(W / 'png/inbox' / (name + '.png')), 'size': 1200})
    (W / 'jobs_batch1.json').write_text(json.dumps(jobs, indent=0) + '\n')
    (W / 'scenes_batch1.json').write_text(json.dumps(metas, indent=1) + '\n')
    print('scenes', len(metas), 'jobs', len(jobs))


if __name__ == '__main__':
    main()
