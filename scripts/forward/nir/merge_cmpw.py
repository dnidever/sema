"""Append the rows/windows of a second comparison (e.g. CRIRES H band) to a first (optical) one.
usage: merge_cmpw.py A_cmpw.json B_cmpw.json OUT.json   (fit_joint EW mode uses the 'flux' rows; FWHM kept per part)"""
import sys, json
a, b = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
fa, fb = a["flux"], b["flux"]; fa["rows"] = fa["rows"] + fb["rows"]; fa["wins"] = fa["wins"] + fb["wins"]
fa["fwhm_b"] = fb["fwhm"]; fa["cont_b"] = fb["cont"]
json.dump(a, open(sys.argv[3] + ".tmp", "w")); import os; os.replace(sys.argv[3] + ".tmp", sys.argv[3])
print(sys.argv[3], len(fa["rows"]) - len(fb["rows"]), "+", len(fb["rows"]), "rows")
