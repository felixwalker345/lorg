"""Check introgression-detector against published human genomes.

Uses the Allen Ancient DNA Resource v62 (Mallick et al. 2024,
doi:10.7910/DVN/FFIDCW), read from a CC0 Zarr copy on Hugging Face. Downloads
about 280 MB into the cache directory. Needs numcodecs as well as the
detector's own requirements.

    python validation/aadr_introgression.py CACHE_DIR
"""

import csv
import io
import logging
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numcodecs
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "introgression-detector"))
from src import pipeline, vcf_parser  # noqa: E402

BASE = "https://huggingface.co/datasets/gebregl/allen_ancient_dna/resolve/main/v62.0_1240k_public"
CACHE = Path(sys.argv[1] if len(sys.argv) > 1 else "aadr_cache")
CHIMP = ["Chimp.REF"]
NEANDERTHALS = ["AltaiNeanderthal_snpAD.DG", "Vindija_snpAD.DG", "Chagyrskaya8_snpAD.DG"]
LOW_COVERAGE_NEANDERTHALS = ["Goyet.SG", "Spy.SG"]
# The same person as a good diploid genome and as a library with its damage intact.
PAIRS = {"Mota": ("I5950.DG", "mota.SG"), "NE6": ("I1496.DG", "NE6.SG"),
         "KO1": ("I1507.DG", "KO1.SG")}


class _Remote(io.RawIOBase):
    """Seekable HTTP file, so single genomes can be read out of the 4 GB zip."""

    def __init__(self, url):
        self.url, self.pos = url, 0
        first = self._get(0, 0)
        self.size = int(first.headers["Content-Range"].split("/")[1])
        self.url = first.geturl()       # the storage address: skip the redirect from now on

    def _get(self, a, b):
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={a}-{b}"})
        for attempt in range(6):
            try:
                return urllib.request.urlopen(req, timeout=60)
            except urllib.error.HTTPError as exc:
                if exc.code != 429 or attempt == 5:
                    raise
                wait = exc.headers.get("Retry-After", "")
                time.sleep(int(wait) if wait.isdigit() else 10 * 2 ** attempt)

    def seekable(self):
        return True

    readable = seekable

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset + (0, self.pos, self.size)[whence]
        return self.pos

    def readinto(self, buffer):
        n = min(len(buffer), self.size - self.pos)
        if n <= 0:
            return 0
        data = self._get(self.pos, self.pos + n - 1).read()
        buffer[:len(data)] = data
        self.pos += len(data)
        return len(data)


def fetch(ids):
    CACHE.mkdir(parents=True, exist_ok=True)
    for ext in ("anno", "ind", "snp"):
        if not (CACHE / ext).exists():
            urllib.request.urlretrieve(f"{BASE}.{ext}", CACHE / ext)
    row = {line.split()[0]: i for i, line in enumerate(open(CACHE / "ind"))}
    todo = [i for i in ids if not (CACHE / f"{i}.npy").exists()]

    def worker(chunk):
        if not chunk:
            return
        archive = zipfile.ZipFile(io.BufferedReader(_Remote(f"{BASE}_ind_chunked.zarr.zip"), 1 << 20))
        for i in chunk:
            g = np.frombuffer(numcodecs.Blosc().decode(archive.read(f"calldata/GT/{row[i]}.0")),
                              np.int8).copy()
            g[g == 3] = -1
            np.save(CACHE / f"{i}.npy", g)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(worker, [todo[k::2] for k in range(2)]))


def population(name, n=20):
    with open(CACHE / "anno", encoding="utf8", errors="replace") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))[1:]
    return [r[0] for r in rows if r[13] == name and r[40].startswith("PASS")][:n]


def autosomes():
    if not (CACHE / "sites.npz").exists():
        rows = [line.split() for line in open(CACHE / "snp")]
        chrom, pos = (np.array([int(r[k]) for r in rows]) for k in (1, 3))
        np.savez(CACHE / "sites.npz", keep=np.flatnonzero(chrom <= 22), chrom=chrom, pos=pos,
                 ref=np.array([r[4] for r in rows]), alt=np.array([r[5] for r in rows]))
    s = np.load(CACHE / "sites.npz")
    k = s["keep"]
    return k, s["chrom"][k], s["pos"][k], s["ref"][k], s["alt"][k]


def damage_per_call(clean, damaged):
    """C read as T (and G as A), less the reverse error, at the clean genome's homozygotes."""
    k, _, _, ref, alt = autosomes()
    a, b = (np.load(CACHE / f"{i}.npy")[k] for i in (clean, damaged))

    def rate(changes):
        n = hits = 0
        for old, new in changes:
            for r, x, hom in ((old, new, 0), (new, old, 2)):
                m = (ref == r) & (alt == x) & (a == hom) & (b >= 0)
                n, hits = n + m.sum(), hits + (b[m] != hom).sum()
        return hits / n
    return rate(("CT", "GA")) - rate(("TC", "AG"))


def run(args):
    name, pops, rates = args
    logging.disable(logging.WARNING)
    k, chrom, pos, ref, alt = autosomes()
    ids = [f"{label}|{i}" for label, members in zip("ABCO", pops) for i in members]
    g = np.stack([np.load(CACHE / f"{i.split('|')[1]}.npy")[k] for i in ids])
    gm = vcf_parser.GenotypeMatrix(ids, chrom.astype(str).astype(object), pos, g,
                                   ref.astype(object), alt.astype(object))
    vcf_parser.parse_vcf = lambda *a, **kw: gm      # skip writing a 1.15 M-line VCF
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "pops").write_text("".join(f"{i}\t{i[0]}\n" for i in ids))
        table = None
        if rates:
            table = tmp / "damage"
            table.write_text("sample\tdamage_rate\n" + "".join(
                f"{i}\t{rates[i[2:]]}\n" for i in ids if i[2:] in rates))
        r = pipeline.run_pipeline(tmp / "unused", tmp / "pops", tmp / "out", p1="A", p2="B",
                                  p3="C", outgroup="O", test="f4_ratio", no_plot=True,
                                  damage_table=table, fixed_sites=True)["genome_wide_result"]
    raw = r["damage"]["uncorrected_z"]
    return (f"{name:44s} D {r['d_statistic']:+.4f}  Z {r['z_score']:+6.2f}"
            f"{'' if raw is None else f' (uncorrected {raw:+.2f})':21s}"
            f"  f_G {r['f4_ratio']:+.3f} +- {r['f4_ratio_se']:.3f}"
            f"{'  significant' if r['significant'] else ''}")


def main():
    fetch([])
    names = ["Yoruba", "ESN", "French", "Han", "GBR", "Sardinian"]
    pop = {n: population(f"{n}.DG") for n in names}
    fetch(sorted({i for p in pop.values() for i in p} | {i for p in PAIRS.values() for i in p}
                 | set(NEANDERTHALS + LOW_COVERAGE_NEANDERTHALS + CHIMP)))
    autosomes()
    measured = {bad: damage_per_call(good, bad) for good, bad in PAIRS.values()}
    print("Damage per call:", {k: round(float(v), 4) for k, v in measured.items()})
    # Correct each person with the rate measured in the other two.
    rates = {k: float(np.mean([v for j, v in measured.items() if j != k])) for k in measured}

    jobs = [(f"{a}, {b}; Neanderthal", (pop[a], pop[b], NEANDERTHALS, CHIMP), None)
            for a, b in (("Yoruba", "French"), ("Yoruba", "Han"), ("Yoruba", "ESN"),
                         ("French", "GBR"), ("French", "Sardinian"))]
    for person, (good, bad) in PAIRS.items():
        jobs += [(f"{person} good, {person} damaged; {label}", ([good], [bad], p3, CHIMP), rates)
                 for label, p3 in (("Neanderthal", NEANDERTHALS), ("Yoruba", pop["Yoruba"]),
                                   ("Han", pop["Han"]))]
    jobs += [("Yoruba, KO1+NE6 good; Neanderthal",
              (pop["Yoruba"], ["I1507.DG", "I1496.DG"], NEANDERTHALS, CHIMP), None),
             ("Yoruba, KO1+NE6 damaged; Neanderthal",
              (pop["Yoruba"], ["KO1.SG", "NE6.SG"], NEANDERTHALS, CHIMP), rates),
             ("Yoruba, French; Goyet+Spy (contaminated)",
              (pop["Yoruba"], pop["French"], LOW_COVERAGE_NEANDERTHALS, CHIMP), None)]
    print("P1, P2; P3 (outgroup: chimpanzee)")
    with ProcessPoolExecutor(2) as pool:
        for line in pool.map(run, jobs):
            print(line, flush=True)


if __name__ == "__main__":
    main()
