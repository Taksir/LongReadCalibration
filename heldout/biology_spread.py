"""Whether an even spread of ambiguous short reads can give the direction of the offset. Added after the results of heldout.biology.

  python -m heldout.biology_spread --run       # -> results/heldout/biology_spread.tsv; needs the inputs of heldout.biology

The units, genes and features are those of heldout.biology. One row per comparison and feature; GTEx rows are means over samples.
observed            long minus short, as in biology_features.tsv
spread              the same shift when long-read usage mixed with equal usage of all annotated isoforms takes the place of the
                    short-read usage. The mixing weight gives the squared disagreement that was observed
spread_weight       this weight
focused             observed shift in the genes whose short-read usage is at least as concentrated as their long-read usage
focused_share       share of these genes
concentration_*     mean over genes of the sum of squared usage
long_main_longer    genes with two main isoforms: share in which the long-read one is longer, as in biology_pairs.tsv
random_shorter      the same genes: chance that another isoform, drawn at random, is shorter than the long-read main isoform
random_longer       the same genes: chance that another isoform, drawn at random, is longer than the short-read main isoform
"""
import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "src"), os.path.join(HERE, "..")]
from heldout import biology as B  # noqa: E402


def spread(A, long, error, ok):
    """Long-read usage mixed with equal usage, at the weight that gives the summed squared error of the genes in ok."""
    even = 1 / np.repeat(A.size, A.size)
    weight = np.sqrt(error[ok].sum() / A.per_gene((even - long) ** 2)[ok].sum())
    return (1 - weight) * long + weight * even, weight


def others(A, g, top, longer):
    """Mean over the genes g of the share of the other isoforms that are longer (or shorter) than the isoform top."""
    more = A.length - np.repeat(A.length[top], A.size)
    return (A.per_gene((more > 0 if longer else more < 0).astype(float))[g] / (A.size[g] - 1)).mean()


def unit_rows(A, u):
    q, long, ok = np.nan_to_num(u["est"][0]), np.nan_to_num(u["long"]), u["ok"]
    mixed, weight = spread(A, long, A.per_gene((q - long) ** 2), ok)
    sharp_short, sharp_long = A.per_gene(q ** 2), A.per_gene(long ** 2)
    focused = ok & (sharp_short >= sharp_long)
    mean = lambda x, g: np.nanmean(np.where(g, x, np.nan), axis=1)  # noqa: E731
    observed, model = A.shifts(q, long), A.shifts(mixed, long)
    top, ref = A.top(q), A.top(long)
    two = np.flatnonzero(ok & (top != ref))
    values = zip(B.FEATURES, mean(observed, ok), mean(model, ok), mean(observed, focused))
    shared = dict(spread_weight=weight, focused_share=focused.sum() / ok.sum(), concentration_short=sharp_short[ok].mean(),
                  concentration_long=sharp_long[ok].mean(), long_main_longer=(A.length[ref[two]] > A.length[top[two]]).mean(),
                  random_shorter=others(A, two, ref, False), random_longer=others(A, two, top, True))
    return [dict(study=u["study"], cell=u["cell"], truth=u["truth"], feature=f, observed=o, spread=m, focused=c, **shared) for f, o, m, c in values]


def analyse(units, iso):
    rows = pd.DataFrame([r for u in units for r in unit_rows(iso[u["study"]], u)])
    return rows.groupby(["study", "cell", "truth", "feature"], sort=False).mean().reset_index()


def run():
    with Pool(3) as pool:
        annotation = dict(zip(B.GTF, pool.map(B.read_annotation, B.GTF.values())))
    studies, d = [B.C.sgnex(), B.C.longbench()], B.G.load()
    gene, group = B.G.make_models(B.G.path("gtex_gencode_v26_gtf"))
    names = pd.Series(list(group)).groupby(np.array(list(group.values()))).agg(",".join).reindex(range(len(gene))).values
    iso = {S.name: B.Isoforms(S.gene, S.transcripts, annotation[S.name]) for S in studies}
    iso["GTEx"] = B.Isoforms(d.gene, names, annotation["GTEx"])
    t = analyse([u for S in studies for u in B.study_units(S)] + list(B.gtex_units(d)), iso)
    t.to_csv(os.path.join(B.OUT, "biology_spread.tsv"), sep="\t", index=False, float_format="%.6g")
    return t


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", action="store_true")
    if p.parse_args().run:
        run()
