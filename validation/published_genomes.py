"""Check kinship, homozygosity, Ne and Fst against published human genomes.

Kinship, homozygosity and LD-based Ne use the Allen Ancient DNA Resource (see
aadr_introgression.py). Diversity and Fst need complete sequence data, so they use
chromosome 22 of 1000 Genomes phase 3. Downloads about 450 MB into the cache.

    python validation/published_genomes.py CACHE_DIR
"""

import csv
import gzip
import importlib
import logging
import re
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from aadr_introgression import CACHE, autosomes, fetch  # argv[1] is the cache here too

ROOT = Path(__file__).resolve().parent.parent
KG = "https://1000genomes.s3.amazonaws.com/release/20130502"
KG_VCF = "ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
CHR22_SEQUENCED = 34_894_545        # non-N bases of chromosome 22 in GRCh37
MUTATION_RATE = 1.25e-8
# Two published genotype sets for the same person.
TWICE = [("S_Adygei-2.DG", "HGDP01401.DG"), ("S_Adygei-1.DG", "HGDP01402.DG"),
         ("S_Balochi-2.DG", "HGDP00058.DG"), ("S_Balochi-1.DG", "HGDP00090.DG"),
         ("S_BantuHerero-1.DG", "HGDP01028.DG"), ("S_BantuHerero-2.DG", "HGDP01035.DG")]
BROTHERS = ("I3949.DG", "I6714.DG")


def load_tool(name, modules=("pipeline", "pipeline_popgen", "vcf_parser")):
    """Every tool calls its package ``src``, so drop the previous one first."""
    for module in [m for m in sys.modules if m == "src" or m.startswith("src.")]:
        del sys.modules[module]
    sys.path.insert(0, str(ROOT / name))
    return [importlib.import_module(f"src.{m}") for m in modules]


def annotations():
    with open(CACHE / "anno", encoding="utf8", errors="replace") as fh:
        return [r for r in list(csv.reader(fh, delimiter="\t"))[1:]
                if r[0].endswith(".DG") and r[40].startswith("PASS")]


def genotypes(vcf_parser, ids):
    k, chrom, pos, ref, alt = autosomes()
    calls = np.stack([np.load(CACHE / f"{i}.npy")[k] for i in ids])
    return vcf_parser.GenotypeMatrix(list(ids), chrom.astype(str).astype(object), pos, calls,
                                     ref.astype(object), alt.astype(object))


def homozygosity_sample(rows):
    """Ten people across the whole range and about 15 with much homozygosity."""
    known = []
    for r in rows:
        try:
            known.append((float(r[25]), r[0]))
        except ValueError:
            continue
    known = sorted(x for x in known if not re.search("Neand|snpAD|Denis", x[1]))
    high = [x for x in known if x[0] > 150]
    spread = [known[i] for i in np.linspace(0, len(known) - 1, 10).astype(int)]
    return sorted({i: v for v, i in spread + high[::len(high) // 14]}.items(), key=lambda x: x[1])


def check_kinship():
    _, pg, vcf = load_tool("kinship-coefficient-calculator")
    ids = [i for pair in TWICE for i in pair] + list(BROTHERS)
    kin, _ = pg.king_kinship(pg.as_float_matrix(genotypes(vcf, ids).dosages), ids)
    pairs = {frozenset((ids.index(a), ids.index(b))) for a, b in [*TWICE, BROTHERS]}
    others = [kin[i, j] for i in range(len(ids)) for j in range(i) if {i, j} not in pairs]
    same = [kin[ids.index(a), ids.index(b)] for a, b in TWICE]
    return (f"KINSHIP same person: {min(same):.3f} to {max(same):.3f} (expect 0.5); brothers: "
            f"{kin[ids.index(BROTHERS[0]), ids.index(BROTHERS[1])]:.3f} (expect 0.25); "
            f"highest of {len(others)} other pairs: {max(others):.3f} (expect 0)")


def check_homozygosity(sample):
    logging.disable(logging.WARNING)
    pipeline, pg, vcf = load_tool("inbreeding-risk-forecaster")
    gm = genotypes(vcf, [i for i, _ in sample])
    runs = pipeline._detect_roh(gm, pipeline.MIN_ROH_LENGTH_KB * 1000)
    froh = pg.f_roh(runs, pipeline._genome_length(gm))
    out, tool = ["HOMOZYGOSITY published cM in runs >4 cM | tool Mb in runs >4 Mb | F_ROH"], []
    for i, published in sample:
        tool.append(sum(r.length for r in runs if r.sample == i and r.length > 4e6) / 1e6)
        out.append(f"  {i:18s}{published:6.0f} {tool[-1]:6.0f}   {froh.get(i, 0):.3f}")
    return "\n".join(out + [f"  correlation {np.corrcoef([p for _, p in sample], tool)[0, 1]:.3f}"])


def check_roh_interpreter(sample):
    """The other homozygosity tool, which has its own detector."""
    logging.disable(logging.WARNING)
    load_tool("roh-interpreter", ())
    from src.froh_calculator import compute_froh
    from src.roh_detector import detect_roh
    from src.vcf_parser import GenotypeData
    k, chrom, pos, _, _ = autosomes()
    out, tool = ["ROH INTERPRETER published cM >4 cM | tool Mb in runs >4 Mb | F_ROH long"], []
    for i, published in sample:
        calls = np.load(CACHE / f"{i}.npy")[k]
        segments = []
        for c in np.unique(chrom):
            at = np.flatnonzero((chrom == c) & (calls >= 0))
            segments += detect_roh(GenotypeData(i, str(c), pos[at].tolist(),
                                                (calls[at] != 1).tolist()))
        tool.append(sum(s.length_bp for s in segments if s.length_bp > 4e6) / 1e6)
        out.append(f"  {i:18s}{published:6.0f} {tool[-1]:6.0f}   {compute_froh(i, segments).froh_long:.3f}")
    return "\n".join(out + [f"  correlation {np.corrcoef([p for _, p in sample], tool)[0, 1]:.3f}"])


def check_ld_ne(groups):
    _, pg, vcf = load_tool("effective-population-size-estimator")
    out = ["NE FROM LD (small isolated populations should be far below large ones)"]
    for name, ids in groups.items():
        gm = genotypes(vcf, ids)
        r = pg.ne_from_ld(pg.as_float_matrix(gm.dosages), gm.chroms)
        out.append(f"  {name:11s} n={len(ids):3d} Ne {r['ne']:.0f} (95% interval {r['ne_lower']:.0f} "
                   f"to {r['ne_upper']:.0f}){'' if r['resolved'] else '  reported as unresolved'}")
    return "\n".join(out)


def check_diversity():
    pipeline, pg, _ = load_tool("effective-population-size-estimator")
    for name in ("integrated_call_samples_v3.20130502.ALL.panel", KG_VCF):
        if not (CACHE / name).exists():
            part, _ = urllib.request.urlretrieve(f"{KG}/{name}", CACHE / f"{name}.part")
            Path(part).rename(CACHE / name)
    with open(CACHE / "integrated_call_samples_v3.20130502.ALL.panel") as fh:
        panel = [line.split() for line in fh][1:]
    people = {p: [r[0] for r in panel if r[1] == p][:25] for p in ("YRI", "CEU", "CHB", "GBR")}
    rows = []
    with gzip.open(CACHE / KG_VCF, "rb") as fh:
        for line in fh:
            if line.startswith(b"##"):
                continue
            if line.startswith(b"#"):
                header = line.decode().split()
                at = 4 * (np.array([header.index(i) for p in people.values() for i in p]) - 9)
                continue
            f = line.split(b"\t", 9)
            if len(f[3]) == 1 and f[4] in (b"A", b"C", b"G", b"T"):
                gt = np.frombuffer(f[9], np.uint8)          # fixed width: "0|1\t"
                dose = (gt[at] == ord("1")).astype(np.int8) + (gt[at + 2] == ord("1"))
                if dose.any():
                    rows.append(dose)
    mat = np.array(rows, float)
    label = [p for p, ids in people.items() for _ in ids]
    out = ["DIVERSITY AND NE (1000 Genomes chromosome 22, 25 people each)"]
    for p in people:
        sub = mat[:, [x == p for x in label]]
        pi = pg.diversity(sub).theta_pi / CHR22_SEQUENCED
        w = pipeline._watterson_ne(sub, CHR22_SEQUENCED, MUTATION_RATE, 29)["ne"]
        out.append(f"  {p}  pi {pi:.5f} per bp  Ne {pi / (4 * MUTATION_RATE):.0f} (Tajima), {w:.0f} (Watterson)")
    for a, b in (("CEU", "GBR"), ("CEU", "CHB"), ("YRI", "CEU"), ("YRI", "CHB")):
        cols = [i for i, x in enumerate(label) if x in (a, b)]
        out.append(f"  Fst {a}-{b} {pg.hudson_fst(mat[:, cols], [label[i] for i in cols])['fst']:.3f}")
    return "\n".join(out)


def main():
    fetch([])
    rows = annotations()
    sample = homozygosity_sample(rows)
    groups = {p: [r[0] for r in rows if r[13] == f"{p}.DG" and r[0].startswith("HGDP")]
              for p in ("Surui", "Karitiana", "Pima", "French", "Yoruba", "Han")}
    fetch(sorted({i for p in TWICE for i in p} | set(BROTHERS) | {i for i, _ in sample}
                 | {i for g in groups.values() for i in g}))
    autosomes()
    with ProcessPoolExecutor(3) as pool:
        for job in [pool.submit(check_kinship), pool.submit(check_homozygosity, sample),
                    pool.submit(check_roh_interpreter, sample),
                    pool.submit(check_ld_ne, groups), pool.submit(check_diversity)]:
            print(job.result(), flush=True)


if __name__ == "__main__":
    main()
