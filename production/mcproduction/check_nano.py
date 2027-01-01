#!/usr/bin/env python3
"""Check a NanoAOD file: check_nano.py FILE N_EVENTS HAS_REWEIGHTING(true/false)"""
import sys
import ROOT

path, n_expected, has_reweighting = sys.argv[1], int(sys.argv[2]), sys.argv[3] == "true"
f = ROOT.TFile.Open(path)
events = f.Get("Events")
n = events.GetEntries()
events.GetEntry(0)
n_weights = {b: getattr(events, "n" + b) for b in ("LHEReweightingWeight", "LHEPdfWeight", "LHEScaleWeight")}
print(f"{path}: {n} events, weights per event: {n_weights}")
if n != n_expected:
    sys.exit(f"ERROR: expected {n_expected} events, found {n}")
if has_reweighting and n_weights["LHEReweightingWeight"] == 0:
    sys.exit("ERROR: the gridpack has reweighting points, but NanoAOD has no reweighting weights")
