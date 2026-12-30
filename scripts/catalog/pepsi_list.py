"""PEPSI deep spectra II (Strassmeier+2018, arXiv 1712.06967) Table 1 star list, S/N per cross-disperser, matched
to GBS v3 by SIMBAD-style name or HD number. -> data/catalogs/pepsi_library.csv"""
import os, re, html, urllib.request, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
raw = os.path.join(ROOT, "data/catalogs/pepsi2_ar5iv.html")
if not os.path.exists(raw):
    req = urllib.request.Request("https://ar5iv.labs.arxiv.org/html/1712.06967", headers={"User-Agent": "Mozilla/5.0"})
    open(raw, "w").write(urllib.request.urlopen(req, timeout=120).read().decode())
GREEK = {"α": "alf", "β": "bet", "γ": "gam", "δ": "del", "ϵ": "eps", "ε": "eps", "ζ": "zet", "η": "eta", "θ": "tet",
         "ι": "iot", "κ": "kap", "λ": "lam", "μ": "mu.", "ν": "nu.", "ξ": "ksi", "ο": "omi", "π": "pi.", "ρ": "rho",
         "σ": "sig", "τ": "tau", "υ": "ups", "φ": "phi", "χ": "chi", "ψ": "psi", "ω": "ome"}
t = re.findall(r"<table.*?</table>", open(raw).read(), re.S)[0]
rows, cls = [], None
for r in re.findall(r"<tr.*?</tr>", t, re.S):
    c = [html.unescape(re.sub(r"<[^>]*>", "", x)).strip() for x in re.findall(r"<t[dh].*?</t[dh]>", r, re.S)]
    if c and c[0] in ("Giants", "Dwarfs"): cls = c[0]; continue
    if len(c) < 8 or not c[2].split()[0].isdigit(): continue
    name = c[0].replace("$", "")
    for k, v in GREEK.items(): name = name.replace(k, v + " ")
    name = re.sub(r"\s+", " ", name).strip()
    rows.append(dict(pepsi_name=name, sptype=c[1], group=cls, **{f"snr_{w}": int(x.split()[0]) for w, x in
                zip(("404", "450", "508", "584", "685", "825"), c[2:8])}))
p = pd.DataFrame(rows)
g = pd.read_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"))
norm = lambda s: re.sub(r"\s+", " ", str(s).replace("*", "")).strip().lower().replace("mu. ", "mu ").replace("nu. ", "nu ").replace("pi. ", "pi ")
gn = {norm(n): h for n, h in zip(g.Name, g.HD) if isinstance(n, str)}
ghd = set(g.HD.astype(str).str.replace(" ", ""))
# bright stars that GBS v3 lists by common name (or not by Bayer name): HD numbers, checked against the GBS Name column
HDMAP = {"alf Boo": "HD124897", "bet Gem": "HD62509", "alf CMi": "HD61421", "alf CMa": "HD48915", "bet Boo": "HD133208",
         "del CrB": "HD141714", "zet Her": "HD150680", "alf UMa": "HD95689", "alf Ari": "HD12929", "gam Aql": "HD186791",
         "bet UMi": "HD131873", "mu. UMa": "HD89758", "sig Boo": "HD128167", "32 Gem": "HD50019"}
def match(n):
    """GBS v3 HD name for a PEPSI star name.

    Parameters
    ----------
    n : str
        PEPSI name, with Greek letters already written as SIMBAD abbreviations (e.g. ``'alf Boo'``).

    Returns
    -------
    str or None
        HD name present in GBS v3 (via the manual ``HDMAP``, an HD number, or the normalized GBS ``Name`` column),
        else None.
    """
    if n in HDMAP: return HDMAP[n] if HDMAP[n] in ghd else None
    if n.startswith("HD "): return n.replace(" ", "") if n.replace(" ", "") in ghd else None
    return gn.get(norm(n))
p["gbs_HD"] = [match(n) for n in p.pepsi_name]
p.to_csv(os.path.join(ROOT, "data/catalogs/pepsi_library.csv"), index=False)
print(len(p), "PEPSI stars;", p.gbs_HD.notna().sum(), "in GBS v3")
print("not matched:", list(p.pepsi_name[p.gbs_HD.isna()]))
