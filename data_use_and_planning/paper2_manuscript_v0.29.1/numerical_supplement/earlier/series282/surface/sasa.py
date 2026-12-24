import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
REF = HERE / "reference/aggregation_propensity.tsv"
REF_SHA256 = "ca4293d207bc9685aa886577e9fe8f54faeb87c5024071e940f0a6ee048fc44e"
MAIN = ("F25","F5","N25","N5")
SINGLE = ("KWW","FFK","WFD","KFF")
DOUBLE = ("WDF","WKW","FKF")
PROBES = (.14,.191)
GRID = np.arange(50.5,350.0,1)
def read(p):
    with p.open() as stream: return list(csv.DictReader(stream,delimiter="\t"))
def dump(p,rows):
    with p.open("w") as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader(); w.writerows(rows)
def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()
