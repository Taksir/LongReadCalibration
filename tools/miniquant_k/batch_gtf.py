"""Write a GTF as batches of whole genes: batch_XXXX.gtf with about n genes each, in file order."""
import sys, os
gtf, outdir, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
def gid(l): return l.split('gene_id "', 1)[1].split('"', 1)[0]
seen, k, out, cur = set(), -1, None, None
with open(gtf) as f:
    for l in f:
        if l.startswith('#'): continue
        g = gid(l)
        if g != cur:
            cur = g
            if g not in seen:
                seen.add(g)
                if (len(seen) - 1) % n == 0:
                    if out: out.close()
                    k += 1; out = open(os.path.join(outdir, f'batch_{k:04d}.gtf'), 'w')
        out.write(l)
if out: out.close()
print('genes', len(seen), 'batches', k + 1)
