#!/usr/bin/env python3
"""Thin single-run read interface; invoke within an authorized compute allocation."""
import argparse
import json
from pathlib import Path
import reader

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    r = reader.read_one(json.loads(a.source.read_text()), a.out)
    print(json.dumps({'status': r['status'], 'run_id':r['run_id'], 'candidate_sha256':r['candidate_sha256'], 'frame_count':r['frame_count']}))

if __name__ == '__main__':
    main()
