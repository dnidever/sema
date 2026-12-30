"""Download the NSO/KPNO solar disk-center FTS atlases from nispdata.nso.edu: directory niratl holds files ph08900-
ph13575 (Wallace, Hinkle & Livingston 1993 photospheric atlas, 7350-11230 A); directory photatl, files wn5500 and up
(1.1-1.8 um). Total 330 files, 53 MB.
usage: python -I get_nso.py DEST      (resumable; skips files present; 3 s between requests: the server returns 403
                                         to fast clients). Fetched files are data only."""
import os, re, sys, time, urllib.request
NSO = "https://nispdata.nso.edu/ftp/pub/atlas/"
UA = {"User-Agent": "sema-download/1.0"}

def get(url):
    """Download a URL and return its content.

    Parameters
    ----------
    url : str
        Address to fetch (300 s timeout).

    Returns
    -------
    bytes
        Response body.
    """
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
        return r.read()

dest = sys.argv[1]; n = nb = 0
for d in ("niratl", "photatl"):
    names = re.findall(r'href="([^"?/][^"/]*)"', get(NSO + d + "/").decode("latin-1"))
    keep = [x for x in names if x == "README" or (d == "niratl" and x.startswith("ph")) or
            (d == "photatl" and re.fullmatch(r"wn\d+", x) and int(x[2:]) >= 5500)]
    print(d, len(keep), "files", flush=True); time.sleep(3)
    for x in keep:
        fn = os.path.join(dest, "nso_" + d, x)
        if os.path.exists(fn) and os.path.getsize(fn) > 0:
            continue
        os.makedirs(os.path.dirname(fn), exist_ok=True)
        try:
            b = get(NSO + d + "/" + x)
        except Exception as e:
            sys.exit(f"STOP at {x}: {e}; rerun to resume")
        open(fn + ".part", "wb").write(b); os.replace(fn + ".part", fn)
        n += 1; nb += len(b); time.sleep(3)
print(f"done: {n} files, {nb/1e6:.1f} MB")
