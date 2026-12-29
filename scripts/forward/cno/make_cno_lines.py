"""Build the list of atomic C and O lines used to tie the CO and OH bands to their elements.

The lines come from the Gaia-ESO line list (Heiter et al. 2021), all with GES gfflag "Y":

* [O I] 6300.30 and 6363.78 (forbidden, theoretical gf, formed in LTE; 6300 is blended with Ni I 6300.34, which is
  synthesized with it);
* [C I] 8727.14 (forbidden; inside the PEPSI range only);
* C I 5052.14, 5380.33 and 6587.61 (high excitation, laboratory gf; weak below about 4500 K).

The O I 7771-5 triplet and O I 6158 are left out because of their strong NLTE effects. The gf priors are 0.03 dex
for the forbidden lines and 0.05 dex for C I.

Usage
-----
    python make_cno_lines.py ROOT

Writes ``ROOT/data/linelists/cno_lines_v1.csv`` and prints the selected lines.
"""
import os
import sys

import numpy as np
import pandas as pd

# (element, air wavelength in Angstrom) -> gf prior width in dex
WANT = {("O", 6300.30): 0.03, ("O", 6363.78): 0.03, ("C", 8727.14): 0.03,
        ("C", 5052.14): 0.05, ("C", 5380.33): 0.05, ("C", 6587.61): 0.05}
A_SUN = {"C": 8.43, "O": 8.69}                        # solar abundances, Asplund et al. (2009)


def read_ges(path):
    """Read the Gaia-ESO line list (VizieR semicolon-separated table).

    Parameters
    ----------
    path : str
        Path to ``ges_heiter2021.tsv.gz``.

    Returns
    -------
    pandas.DataFrame
        The line list, with numeric columns ``Ion``, ``lambda`` (Angstrom), ``loggf``, ``e_loggf``, ``Elow`` and
        ``Eup`` (eV), and stripped string columns ``Element``, ``gfflag``, ``synflag`` and ``r_loggf``.
    """
    t = pd.read_csv(path, sep=";", comment="#", skiprows=[1, 2], skipinitialspace=True, dtype=str).dropna(how="all")
    t.columns = [c.strip() for c in t.columns]
    for c in ["Ion", "lambda", "loggf", "e_loggf", "Elow", "Eup"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    for c in ["Element", "gfflag", "synflag", "r_loggf"]:
        t[c] = t[c].astype(str).str.strip()
    return t


def select_lines(t, want=WANT):
    """Pick the wanted neutral C and O lines from the Gaia-ESO list.

    Parameters
    ----------
    t : pandas.DataFrame
        Gaia-ESO line list from `read_ges`.
    want : dict, optional
        Maps (element, air wavelength in Angstrom) to the gf prior width in dex.

    Returns
    -------
    pandas.DataFrame
        One row per line, in the SEMA line-list format: ``species``, ``Element``, ``Ion``, ``wave_air``, ``e_loggf``
        (the prior width), ``r_loggf``, ``synflag``, ``Elow``, ``Eup``, ``ncomp``, ``loggf``, plus ``X`` (a rough
        solar line-strength index), ``n_tell_px`` = 0 and ``tell_free`` = True.

    Raises
    ------
    AssertionError
        If a wanted line does not match exactly one gfflag "Y" entry within 0.02 Angstrom.
    """
    rows = []
    for (el, w), sig in want.items():
        m = t[(t.Element == el) & (t.Ion == 1) & (np.abs(t["lambda"] - w) < 0.02) & (t.gfflag == "Y")]
        assert len(m) == 1, (el, w, len(m))
        r = m.iloc[0]
        rows.append(dict(species=f"{el} I", Element=el, Ion=1, wave_air=r["lambda"], e_loggf=sig, r_loggf=r.r_loggf,
                         synflag=r.synflag, Elow=r.Elow, Eup=r.Eup, ncomp=1, loggf=r.loggf))
    o = pd.DataFrame(rows)
    # line-strength index at the solar temperature: log gf + log eps - theta * Elow + log(lambda / 5000) - 1.5
    o["X"] = o.loggf + o.Element.map(A_SUN) - 12 - (5040 / 5772) * o.Elow + np.log10(o.wave_air / 5000) - 1.5
    o["n_tell_px"] = 0
    o["tell_free"] = True
    return o


def main(root):
    """Select the C/O lines, report the distance to the nearest existing line, and write the CSV.

    Parameters
    ----------
    root : str
        SEMA repository root.
    """
    o = select_lines(read_ges(os.path.join(root, "data/linelists/ges_heiter2021.tsv.gz")))
    have = pd.read_csv(os.path.join(root, "data/linelists/sun_mol_lines_v1_mg_h.csv")).wave_air.values
    o["nearest_existing"] = [np.min(np.abs(have - w)) for w in o.wave_air]     # Angstrom, for checking blends
    print(o[["species", "wave_air", "loggf", "Elow", "synflag", "X", "nearest_existing"]].to_string())
    o.drop(columns="nearest_existing").to_csv(os.path.join(root, "data/linelists/cno_lines_v1.csv"), index=False,
                                              float_format="%.4f")


if __name__ == "__main__":
    main(sys.argv[1])
