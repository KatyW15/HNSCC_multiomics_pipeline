#!/usr/bin/env python3
"""Coverage QC for tumor/normal WGS: genome-wide stoplight coverage, GC bias, and driver-gene coverage.

Standard library only (Python >= 3.6); the only other tool needed is samtools (for the `depth` input).

Samplesheet (CSV with header): patient,sample,status,cram,regions
  status   normal/tumor (sarek's 0/1 also works)
  cram     CRAM/BAM (only needed for the `depth` step; must be indexed)
  regions  that sample's mosdepth `--by <window>` regions.bed.gz (sarek: reports/mosdepth/<sample>/<sample>.recal.regions.bed.gz)

Steps, all writing into --outdir:
  cds     --gtf GTF.gz | --bed BED, --genes A,B,C [--extra-bed BED]  -> cds_regions.bed, gene_spans.txt
          (--bed: a prebuilt target BED with chrom, start, end, gene, exon, e.g. target_cds_gencode_v46.bed made by
          this step from the GTF; for clusters whose compute nodes cannot download the GTF)
  depth   --samplesheet CSV  < `samtools depth -a -H` over gene_spans.txt, CRAMs in samplesheet order
                                                         -> cds_depth_matrix.tsv.gz
  bins    --samplesheet CSV [--binsize N]                -> genome_bins.tsv, genome_depth_hist.tsv
  gc      --fasta FASTA [--binsize N]                    -> gc_bins.tsv
  report  --samplesheet CSV [thresholds]                 -> coverage_qc_report.html, fig*.svg, coverage_qc_metrics.tsv,
                                                            coverage_qc_pairs.tsv, cds_gene_coverage.tsv,
                                                            cds_exon_coverage.tsv, cds_pair_gene.tsv, coverage_qc_mqc.tsv (MultiQC)
Pair callability: a target base is callable when the tumor has >= --red reads and the normal >= --normal-min (default
--red). Detection power per pair x gene: mean over the gene's target bases of P(>= --power-alt alt reads) for a
mutation at --power-vaf in the tumor (binomial on the tumor depth), counting only bases where the normal has
>= --normal-min reads.
`report` uses whatever inputs exist; missing ones just drop the matching figure/metric.
"""
import argparse
import csv
import datetime
import gzip
import html
import math
import os
import sys

PRIMARY = ['chr%s' % c for c in list(range(1, 23)) + ['X', 'Y']]
PRIMARY_SET = set(PRIMARY)
AUTOSOMES = set(PRIMARY[:22])
COL = {'red': '#d7301f', 'amber': '#f0a830', 'green': '#2e9e5b', 'none': '#d4d4d4'}
STATUS_COL = {'PASS': COL['green'], 'WARN': COL['amber'], 'FAIL': COL['red'], 'NA': COL['none']}
RANK = {'PASS': 0, 'NA': 0, 'WARN': 1, 'FAIL': 2}
FONT = 'font-family="Helvetica,Arial,sans-serif"'


# ----------------------------------------------------------------------------------------------- inputs
def read_sheet(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    if not rows or not {'patient', 'sample', 'status'} <= set(rows[0]):
        sys.exit('samplesheet %s needs columns patient,sample,status (+ cram, regions)' % path)
    for r in rows:
        r['status'] = 'tumor' if r['status'].strip().lower() in ('1', 'tumor', 't') else 'normal'
    return rows


def display_order(sheet):
    return sorted(sheet, key=lambda r: (r['patient'], r['status'] != 'normal', r['sample']))


def chrom_key(c):
    return PRIMARY.index(c) if c in PRIMARY_SET else 99


def opt(path):
    return path if os.path.exists(path) else None


# ----------------------------------------------------------------------------------------------- cds
def step_cds(a):
    wanted = set(g for g in a.genes.split(',') if g)
    found, exons = set(), []
    if bool(a.gtf) == bool(a.bed):
        sys.exit('cds: give exactly one of --gtf or --bed')
    if a.bed:
        for c, s, e, gene, ex in read_bed(a.bed):
            if gene in wanted:
                found.add(gene)
                exons.append((c, s, e, gene, ex))
    with (gzip.open(a.gtf, 'rt') if a.gtf else open(os.devnull)) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if f[2] != 'CDS' or 'Ensembl_canonical' not in f[8]:
                continue
            attrs = {}
            for kv in f[8].split(';'):
                kv = kv.strip()
                if ' ' in kv and not kv.startswith('tag '):
                    k, v = kv.split(' ', 1)
                    attrs[k] = v.strip('"')
            if attrs.get('gene_name') in wanted:
                found.add(attrs['gene_name'])
                exons.append((f[0], int(f[3]) - 1, int(f[4]), attrs['gene_name'], attrs.get('exon_number', '.')))
    if a.extra_bed:
        for line in open(a.extra_bed):
            if line.strip() and not line.startswith('#'):
                c, s, e, name, part = line.rstrip('\n').split('\t')[:5]
                exons.append((c, int(s), int(e), name, part))
                found.add(name)
    exons.sort(key=lambda x: (chrom_key(x[0]), x[1]))
    with open(os.path.join(a.outdir, 'cds_regions.bed'), 'w') as o:
        for x in exons:
            o.write('%s\t%d\t%d\t%s\t%s\n' % x)
    span = {}
    for c, s, e, gene, _ in exons:
        old = span.get(gene, (c, s, e))
        span[gene] = (c, min(old[1], s), max(old[2], e))
    with open(os.path.join(a.outdir, 'gene_spans.txt'), 'w') as o:
        for gene in sorted(span, key=lambda g: (chrom_key(span[g][0]), span[g][1])):
            c, s, e = span[gene]
            o.write('%s:%d-%d\n' % (c, s + 1, e))
    missing = wanted - found
    print('cds: %d regions in %d genes; not found in %s: %s' % (len(exons), len(found), 'GTF' if a.gtf else 'target BED',
                                                                ', '.join(sorted(missing)) or 'none'))


def read_bed(path):
    out = []
    for line in open(path):
        if not line.strip() or line.startswith('#'):
            continue
        c, s, e, gene, exon = line.rstrip('\n').split('\t')[:5]
        out.append((c, int(s), int(e), gene, exon))
    return out


# ----------------------------------------------------------------------------------------------- depth
def step_depth(a):
    sheet = read_sheet(a.samplesheet)
    exons = read_bed(os.path.join(a.outdir, 'cds_regions.bed'))
    where = {}
    for i, (c, s, e, _, _) in enumerate(exons):
        for p in range(s + 1, e + 1):
            where.setdefault((c, p), i)
    seen, ncol = set(), None
    with gzip.open(os.path.join(a.outdir, 'cds_depth_matrix.tsv.gz'), 'wt') as mat:
        mat.write('chrom\tpos\tgene\texon\t' + '\t'.join(r['sample'] for r in sheet) + '\n')
        for line in sys.stdin:
            f = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                ncol = len(f) - 2
                if ncol != len(sheet):
                    sys.exit('samtools depth has %d samples, samplesheet has %d' % (ncol, len(sheet)))
                continue
            key = (f[0], int(f[1]))
            i = where.get(key)
            if i is None or key in seen:
                continue
            seen.add(key)
            mat.write('%s\t%s\t%s\t%s\t%s\n' % (f[0], f[1], exons[i][3], exons[i][4], '\t'.join(f[2:])))
    if ncol is None:
        sys.exit('no samtools depth output on stdin')
    if len(where) - len(seen):
        print('WARNING: %d of %d target positions had no depth line' % (len(where) - len(seen), len(where)))
    print('depth: %d samples x %d target positions' % (ncol, len(seen)))


# ----------------------------------------------------------------------------------------------- bins
def step_bins(a):
    sheet = read_sheet(a.samplesheet)
    b = a.binsize
    with open(os.path.join(a.outdir, 'genome_bins.tsv'), 'w') as o, \
            open(os.path.join(a.outdir, 'genome_depth_hist.tsv'), 'w') as oh:
        o.write('sample\tchrom\tbin_start\tmean\tmedian\tpct_zero\n')
        oh.write('sample\tdepth\tbp\n')  # autosomes, windows with depth > 0, depth rounded, capped at 1000
        for r in sheet:
            path = r.get('regions', '')
            if not path or not os.path.exists(path):
                print('bins: no regions file for %s, skipped' % r['sample'])
                continue
            sample, widths, hist, cur, acc = r['sample'], [], {}, None, None

            def flush():
                if cur is None:
                    return
                covered, zero, sumd, ds = acc
                if covered == 0:
                    vals = ['NA', 'NA', '100.0']
                else:
                    ds.sort()
                    run, med = 0, ds[-1][0]
                    for d, length in ds:
                        run += length
                        if run >= covered / 2.0:
                            med = d
                            break
                    vals = ['%.1f' % (sumd / covered), '%.1f' % med, '%.1f' % (100.0 * zero / (covered + zero))]
                o.write('\t'.join([sample, cur[0], str(cur[1] * b)] + vals) + '\n')

            with gzip.open(path, 'rt') as fh:
                for line in fh:
                    c, s, e, d = line.rstrip('\n').split('\t')[:4]
                    if c not in PRIMARY_SET:
                        continue
                    s, e, d = int(s), int(e), float(d)
                    length = e - s
                    if len(widths) < 2000:
                        widths.append(length)
                    key = (c, ((s + e) // 2) // b)
                    if key != cur:
                        flush()
                        cur, acc = key, [0, 0, 0.0, []]
                    if d == 0:  # assembly gaps (N) are exactly 0: kept out of depth stats
                        acc[1] += length
                        continue
                    acc[0] += length
                    acc[2] += d * length
                    acc[3].append((d, length))
                    if c in AUTOSOMES:
                        k = min(int(d + 0.5), 1000)
                        hist[k] = hist.get(k, 0) + length
                flush()
            for k in sorted(hist):
                oh.write('%s\t%d\t%d\n' % (sample, k, hist[k]))
            widths.sort()
            print('bins: %s (mosdepth window %d bp)' % (sample, widths[len(widths) // 2]), flush=True)


# ----------------------------------------------------------------------------------------------- gc
def step_gc(a):
    b = a.binsize
    with open(a.fasta) as fh, open(os.path.join(a.outdir, 'gc_bins.tsv'), 'w') as o:
        o.write('chrom\tbin_start\tgc\tn_frac\n')

        def flush(c, start, cnt):
            total = sum(cnt)
            if total:
                acgt = cnt[0] + cnt[1]
                o.write('%s\t%d\t%s\t%.3f\n' % (c, start, '%.4f' % (cnt[0] / acgt) if acgt else 'NA', cnt[2] / total))

        chrom, pos, cnt = None, 0, [0, 0, 0]
        for line in fh:
            if line.startswith('>'):
                if chrom in PRIMARY_SET and pos % b:
                    flush(chrom, pos - pos % b, cnt)
                chrom, pos, cnt = line[1:].split()[0], 0, [0, 0, 0]
                continue
            if chrom not in PRIMARY_SET:
                continue
            seq = line.strip().upper()
            while seq:
                piece, seq = seq[:b - pos % b], seq[b - pos % b:]
                g = piece.count('G') + piece.count('C')
                t = piece.count('A') + piece.count('T')
                cnt[0] += g
                cnt[1] += t
                cnt[2] += len(piece) - g - t
                pos += len(piece)
                if pos % b == 0:
                    flush(chrom, pos - b, cnt)
                    cnt = [0, 0, 0]
        if chrom in PRIMARY_SET and pos % b:
            flush(chrom, pos - pos % b, cnt)
    print('gc: done')


# ----------------------------------------------------------------------------------------------- report: metrics
def fnum(x):
    return None if x in ('NA', '', None) else float(x)


def hist_metrics(path, red, green):
    h = {}
    for row in csv.DictReader(open(path), delimiter='\t'):
        h.setdefault(row['sample'], []).append((int(row['depth']), int(row['bp'])))
    out = {}
    for s, rows in h.items():
        total = sum(bp for _, bp in rows)
        run, med = 0, None
        for d, bp in sorted(rows):
            run += bp
            if med is None and run >= total / 2.0:
                med = d
        out[s] = {'mean_depth': sum(d * bp for d, bp in rows) / total, 'median_depth': med,
                  'pct_ge_red': 100.0 * sum(bp for d, bp in rows if d >= red) / total,
                  'pct_ge_green': 100.0 * sum(bp for d, bp in rows if d >= green) / total}
    return out


def gc_cutoffs(gcb, tail):
    """GC of the reference's autosomal bins (<10% N): (low cutoff, median, high cutoff) at the given tail quantile."""
    ref = sorted(v[0] for (c, _), v in gcb.items() if c in AUTOSOMES and v[0] is not None and v[1] < 0.1)
    if not ref:
        return None
    q = lambda f: ref[min(len(ref) - 1, int(f * len(ref)))]
    return q(tail), q(0.5), q(1 - tail)


def gc_bias(bins, gcb, lo_cut, hi_cut):
    """Per sample: normalised depth by GC (1%-wide buckets) and the high-/low-GC depth ratio, autosomes only."""
    out = {}
    for s, rows in bins.items():
        pts = []
        for c, st, mean, _ in rows:
            g = gcb.get((c, st))
            if c in AUTOSOMES and mean is not None and g and g[0] is not None and g[1] < 0.1:
                pts.append((g[0], mean))
        if len(pts) < 50:
            continue
        means = sorted(m for _, m in pts)
        mid = means[len(means) // 2]
        if mid <= 0:
            continue
        buckets = {}
        for g, m in pts:
            buckets.setdefault(int(g * 100), []).append(m / mid)
        curve = [((k + 0.5) / 100, sum(v) / len(v)) for k, v in sorted(buckets.items()) if len(v) >= 5]
        hi = [m / mid for g, m in pts if g >= hi_cut]
        lo = [m / mid for g, m in pts if g <= lo_cut]
        ratio = (sum(hi) / len(hi)) / (sum(lo) / len(lo)) if hi and lo and sum(lo) > 0 else None
        out[s] = {'curve': curve, 'gc_ratio': ratio}
    return out


def binom_power(vaf, alt_min, max_depth=2000):
    """table[d] = P(X >= alt_min), X ~ Binomial(d, vaf)"""
    out = []
    for d in range(max_depth + 1):
        below = sum(_comb(d, k) * vaf ** k * (1 - vaf) ** (d - k) for k in range(min(alt_min, d + 1)))
        out.append(max(0.0, 1.0 - below))
    return out


def _comb(n, k):   # math.comb needs Python 3.8; Alpine's system python3 is 3.6
    if k < 0 or k > n:
        return 0
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


def cds_stats(path, sheet, red, green, normal_min=None, power=None):
    """Per sample x gene and per sample x exon: bp, mean, pct >= red/green; per pair x gene: bp, callable bp
    (tumor >= red, normal >= normal_min), summed detection power (power[tumor depth] where the normal >= normal_min)."""
    normal_min = red if normal_min is None else normal_min
    pairs = {}
    for r in sheet:
        pairs.setdefault(r['patient'], {})[r['status']] = r['sample']
    gene_order, exon_order, g, e, p = [], [], {}, {}, {}
    with gzip.open(path, 'rt') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        samples = header[4:]
        idx = dict((s, i) for i, s in enumerate(samples))
        prs = [(pt, idx.get(d.get('tumor')), idx.get(d.get('normal'))) for pt, d in sorted(pairs.items())]
        for line in fh:
            f = line.rstrip('\n').split('\t')
            gene, ex, d = f[2], (f[2], f[3]), [int(x) for x in f[4:]]
            if gene not in g:
                gene_order.append(gene)
                g[gene] = [[0, 0, 0, 0] for _ in samples]
            if ex not in e:
                exon_order.append(ex)
                e[ex] = [[0, 0, 0, 0, 10 ** 9, f[0], int(f[1]), int(f[1])] for _ in samples]
            for j, v in enumerate(d):
                gg, ee = g[gene][j], e[ex][j]
                gg[0] += 1
                gg[1] += v
                gg[2] += v >= red
                gg[3] += v >= green
                ee[0] += 1
                ee[1] += v
                ee[2] += v >= red
                ee[3] += v >= green
                ee[4] = min(ee[4], v)
                ee[6] = min(ee[6], int(f[1]))
                ee[7] = max(ee[7], int(f[1]))
            for pt, t, n in prs:
                if t is None or n is None:
                    continue
                pp = p.setdefault((pt, gene), [0, 0, 0.0])
                pp[0] += 1
                pp[1] += d[t] >= red and d[n] >= normal_min
                if power is not None and d[n] >= normal_min:
                    pp[2] += power[min(d[t], len(power) - 1)]
    return samples, gene_order, exon_order, g, e, p


def grade(value, pass_at, warn_at, higher_better=True):
    if value is None:
        return 'NA'
    if higher_better:
        return 'PASS' if value >= pass_at else 'WARN' if value >= warn_at else 'FAIL'
    return 'PASS' if value <= pass_at else 'WARN' if value <= warn_at else 'FAIL'


def band(pct, a):
    if pct is None:
        return 'none'
    return 'green' if pct >= a.gene_pass else 'amber' if pct >= a.gene_warn else 'red'


def depth_cat(d, a):
    if d is None:
        return 'none'
    return 'red' if d < a.red else 'amber' if d < a.green else 'green'


def fmt(x, nd=1):
    return 'NA' if x is None else ('%.' + str(nd) + 'f') % x


# ----------------------------------------------------------------------------------------------- report: svg
def svg_open(w, h, title):
    return ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" %s>'
            % (w, h, w, h, FONT), '<rect width="100%" height="100%" fill="#ffffff"/>',
            '<text x="10" y="20" font-size="14" font-weight="bold" fill="#222">%s</text>' % html.escape(title)]


def legend(x, y, items):
    out = []
    for label, color in items:
        out.append('<rect x="%.1f" y="%d" width="12" height="10" fill="%s"/>' % (x, y - 9, color))
        out.append('<text x="%.1f" y="%d" font-size="11" fill="#333">%s</text>' % (x + 16, y, html.escape(label)))
        x += 24 + 6.2 * len(label)
    return out


def binlabel(b):
    return '%g-Mb' % (b / 1e6) if b >= 1000000 else '%g-kb' % (b / 1e3)


def row_label(r):
    return '%s %s' % (r['patient'], 'T' if r['status'] == 'tumor' else 'N')


def fig_genome(order, bins, hm, a):
    keys = sorted(set((c, st) for rows in bins.values() for c, st, _, _ in rows if c != 'chrY'),
                  key=lambda k: (chrom_key(k[0]), k[1]))
    bw, gap, left, top, rowh, pgap, barw = 0.4, 3, 120, 62, 9, 5, 150
    xpos, chroms, x, last = {}, [], left, None
    for k in keys:
        if k[0] != last:
            if last is not None:
                chroms[-1][2] = x
                x += gap
            chroms.append([k[0], x, x])
            last = k[0]
        xpos[k] = x
        x += bw
    if chroms:
        chroms[-1][2] = x
    heat_right = x
    rows = [r for r in order if r['sample'] in bins]
    npat = len(set(r['patient'] for r in rows))
    height = top + len(rows) * rowh + npat * pgap + 30
    width = max(1000, int(heat_right + 30 + barw + 60))
    out = svg_open(width, height, 'Coverage across the genome (%s bins, median depth; autosomes + chrX)' % binlabel(a.binsize))
    out += legend(10, 40, [('< %dx' % a.red, COL['red']), ('%d-%dx' % (a.red, a.green - 1), COL['amber']),
                           ('>= %dx' % a.green, COL['green']), ('no data / gap', COL['none'])])
    for c, x0, x1 in chroms:
        out.append('<text x="%.1f" y="%d" font-size="9" text-anchor="middle" fill="#444">%s</text>'
                   % ((x0 + x1) / 2, top - 4, c[3:]))
    bx = heat_right + 30
    out.append('<text x="%.1f" y="%d" font-size="10" fill="#444">%% autosome bases</text>' % (bx, top - 4))
    y, prev = top, None
    for r in rows:
        if r['patient'] != prev:
            y += pgap if prev is not None else 0
            prev = r['patient']
        med = dict(((c, st), m) for c, st, _, m in bins[r['sample']])
        out.append('<text x="%d" y="%.1f" font-size="8.5" text-anchor="end" fill="#222">%s</text>'
                   % (left - 6, y + rowh - 1.5, html.escape(row_label(r))))
        run = None  # [cat, chrom, x0, x1]
        for k in keys:
            cat = depth_cat(med.get(k), a)
            if run and run[0] == cat and run[1] == k[0]:
                run[3] = xpos[k] + bw
                continue
            if run:
                out.append('<rect x="%.2f" y="%d" width="%.2f" height="%d" fill="%s"/>'
                           % (run[2], y, run[3] - run[2], rowh - 1, COL[run[0]]))
            run = [cat, k[0], xpos[k], xpos[k] + bw]
        if run:
            out.append('<rect x="%.2f" y="%d" width="%.2f" height="%d" fill="%s"/>'
                       % (run[2], y, run[3] - run[2], rowh - 1, COL[run[0]]))
        m = hm.get(r['sample'])
        if m:
            lo, hi = 100 - m['pct_ge_red'], m['pct_ge_green']
            xx = bx
            for w, colr in ((lo, COL['red']), (100 - lo - hi, COL['amber']), (hi, COL['green'])):
                out.append('<rect x="%.2f" y="%d" width="%.2f" height="%d" fill="%s"><title>%s: %.1f%%</title></rect>'
                           % (xx, y, w * barw / 100, rowh - 1, colr, html.escape(r['sample']), w))
                xx += w * barw / 100
            out.append('<text x="%.1f" y="%.1f" font-size="8.5" fill="#222">%.0f%% &#8805;%dx</text>'
                       % (bx + barw + 4, y + rowh - 1.5, m['pct_ge_red'], a.red))
        y += rowh
    out.append('<text x="10" y="%d" font-size="10" fill="#555">chrX is expected to be ~half depth in XY samples. '
               'Bar: share of autosomal bases &lt;%dx / %d-%dx / &#8805;%dx (from mosdepth windows).</text>'
               % (height - 10, a.red, a.red, a.green - 1, a.green))
    out.append('</svg>')
    return '\n'.join(out)


def fig_gc(order, gcb, metrics, a):
    pw, ph, ml, mt, gap = 400, 260, 50, 72, 40
    x0, x1, y0, y1 = 0.33, 0.62, 0.0, 2.0
    width, height = 2 * (ml + pw) + gap, mt + ph + 70
    out = svg_open(width, height, 'GC bias: depth relative to the sample median, by GC content of %s bins' % binlabel(a.binsize))
    out += legend(10, 40, [('|log2 ratio| <= %.2f' % a.gc_pass, COL['green']), ('<= %.2f' % a.gc_warn, COL['amber']),
                           ('> %.2f' % a.gc_warn, COL['red'])])
    for pi, status in enumerate(('normal', 'tumor')):
        ox = ml + pi * (ml + pw + gap)
        sx = lambda g: ox + (g - x0) / (x1 - x0) * pw
        sy = lambda v: mt + ph - (min(max(v, y0), y1) - y0) / (y1 - y0) * ph
        out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#999"/>' % (ox, mt, pw, ph))
        out.append('<text x="%d" y="%d" font-size="12" font-weight="bold" fill="#333">%ss</text>' % (ox, mt - 6, status.capitalize()))
        for gx in (0.35, 0.40, 0.45, 0.50, 0.55, 0.60):
            out.append('<line x1="%.1f" x2="%.1f" y1="%d" y2="%d" stroke="#eee"/>' % (sx(gx), sx(gx), mt, mt + ph))
            out.append('<text x="%.1f" y="%d" font-size="10" text-anchor="middle" fill="#444">%d%%</text>' % (sx(gx), mt + ph + 14, gx * 100))
        for gx, dash in ((a.gc_lo, '5 3'), (a.gc_med, '1 2'), (a.gc_hi, '5 3')):
            out.append('<line x1="%.1f" x2="%.1f" y1="%d" y2="%d" stroke="#555" stroke-dasharray="%s"/>' % (sx(gx), sx(gx), mt, mt + ph, dash))
        out.append('<text x="%.1f" y="%d" font-size="9" text-anchor="middle" fill="#555">ref median</text>' % (sx(a.gc_med), mt + 10))
        for gy in (0.5, 1.0, 1.5, 2.0):
            out.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="%s" %s/>'
                       % (ox, ox + pw, sy(gy), sy(gy), '#888' if gy == 1 else '#eee', 'stroke-dasharray="4 3"' if gy == 1 else ''))
            out.append('<text x="%d" y="%.1f" font-size="10" text-anchor="end" fill="#444">%.1f</text>' % (ox - 4, sy(gy) + 3, gy))
        out.append('<text x="%.1f" y="%d" font-size="11" text-anchor="middle" fill="#333">GC content of bin</text>' % (ox + pw / 2, mt + ph + 30))
        if pi == 0:
            out.append('<text x="14" y="%.1f" font-size="11" fill="#333" transform="rotate(-90 14 %.1f)" text-anchor="middle">'
                       'depth / sample median</text>' % (mt + ph / 2, mt + ph / 2))
        for r in sorted((r for r in order if r['status'] == status and r['sample'] in gcb),
                        key=lambda r: abs(math.log(gcb[r['sample']]['gc_ratio'] or 1, 2))):
            gb = gcb[r['sample']]
            st = metrics[r['sample']]['gc_status']
            pts = ' '.join('%.1f,%.1f' % (sx(g), sy(v)) for g, v in gb['curve'] if x0 <= g <= x1)
            out.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.3" stroke-opacity="0.75">'
                       '<title>%s  high/low-GC ratio %s</title></polyline>'
                       % (pts, STATUS_COL[st], html.escape(r['sample']), fmt(gb['gc_ratio'], 2)))
    out.append('<text x="10" y="%d" font-size="10" fill="#555">Flat line at 1.0 = no GC bias. Ratio = depth of the %g%% most GC-rich bins (&#8805;%.1f%%) '
               '/ the %g%% most GC-poor (&#8804;%.1f%%), from the reference; dotted = reference median GC %.1f%%. Autosomes, bins &lt;10%% N.</text>'
               % (height - 10, a.gc_tail * 100, a.gc_hi * 100, a.gc_tail * 100, a.gc_lo * 100, a.gc_med * 100))
    out.append('</svg>')
    return '\n'.join(out)


def fig_genes(order, samples, genes, g, a):
    idx = dict((s, i) for i, s in enumerate(samples))
    cols = [r for r in order if r['sample'] in idx]
    cw, ch, left, top = 19, 14, 110, 120
    npat = len(set(r['patient'] for r in cols))
    width, height = max(900, left + len(cols) * cw + npat * 3 + 20), top + len(genes) * ch + 40
    out = svg_open(width, height, 'Driver-gene coverage per sample (number = mean depth; colour = %% of bases >= %dx)' % a.red)
    out += legend(10, 40, [('>= %g%%' % a.gene_pass, COL['green']), ('%g-%g%%' % (a.gene_warn, a.gene_pass), COL['amber']),
                           ('< %g%%' % a.gene_warn, COL['red'])])
    xs, x, prev = [], left, None
    for r in cols:
        if prev is not None and r['patient'] != prev:
            x += 3
        prev = r['patient']
        xs.append(x)
        out.append('<text x="%.1f" y="%d" font-size="8.5" fill="#222" transform="rotate(-60 %.1f %d)">%s</text>'
                   % (x + cw / 2, top - 4, x + cw / 2, top - 4, html.escape(row_label(r))))
        x += cw
    for gi, gene in enumerate(genes):
        y = top + gi * ch
        out.append('<text x="%d" y="%.1f" font-size="9.5" text-anchor="end" fill="#222">%s</text>' % (left - 5, y + ch - 3.5, html.escape(gene)))
        for r, cx in zip(cols, xs):
            n, tot, gr, gg = g[gene][idx[r['sample']]]
            pct = 100.0 * gr / n if n else None
            cat = band(pct, a)
            out.append('<rect x="%.1f" y="%d" width="%d" height="%d" fill="%s"><title>%s %s: mean %.1fx, %s%% &#8805;%dx, %s%% &#8805;%dx (%d bp)</title></rect>'
                       % (cx, y, cw - 1, ch - 1, COL[cat], html.escape(r['sample']), html.escape(gene), tot / n if n else 0,
                          fmt(pct), a.red, fmt(100.0 * gg / n if n else None), a.green, n))
            out.append('<text x="%.1f" y="%.1f" font-size="7.5" text-anchor="middle" fill="%s" pointer-events="none">%d</text>'
                       % (cx + (cw - 1) / 2, y + ch - 4, '#222' if cat in ('amber', 'none') else '#fff', round(tot / n) if n else 0))
    out.append('<text x="10" y="%d" font-size="10" fill="#555">Canonical CDS exons (GENCODE, Ensembl_canonical) plus extra regions; '
               'samtools depth, MAPQ &#8805; %d, duplicates excluded.</text>' % (height - 10, a.mapq))
    out.append('</svg>')
    return '\n'.join(out)


def fig_pairs(patients, genes, p, a):
    cw, ch, left, top = 26, 14, 110, 90
    width, height = max(900, left + len(patients) * cw + 20), top + len(genes) * ch + 40
    out = svg_open(width, height, 'Callable driver-gene bases per pair (%% with tumor >= %dx AND normal >= %dx)' % (a.red, a.normal_min))
    out += legend(10, 40, [('>= %g%%' % a.gene_pass, COL['green']), ('%g-%g%%' % (a.gene_warn, a.gene_pass), COL['amber']),
                           ('< %g%%' % a.gene_warn, COL['red'])])
    for pi, pt in enumerate(patients):
        x = left + pi * cw
        out.append('<text x="%.1f" y="%d" font-size="8.5" fill="#222" transform="rotate(-60 %.1f %d)">%s</text>'
                   % (x + cw / 2, top - 4, x + cw / 2, top - 4, html.escape(pt)))
    for gi, gene in enumerate(genes):
        y = top + gi * ch
        out.append('<text x="%d" y="%.1f" font-size="9.5" text-anchor="end" fill="#222">%s</text>' % (left - 5, y + ch - 3.5, html.escape(gene)))
        for pi, pt in enumerate(patients):
            n, ok = p.get((pt, gene), (0, 0, 0.0))[:2]
            pct = 100.0 * ok / n if n else None
            cat = band(pct, a)
            x = left + pi * cw
            out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"><title>%s %s: %s%% callable (%d bp)</title></rect>'
                       % (x, y, cw - 1, ch - 1, COL[cat], html.escape(pt), html.escape(gene), fmt(pct), n))
            out.append('<text x="%.1f" y="%.1f" font-size="7.5" text-anchor="middle" fill="%s" pointer-events="none">%s</text>'
                       % (x + (cw - 1) / 2, y + ch - 4, '#222' if cat in ('amber', 'none') else '#fff',
                          '' if pct is None else '%d' % math.floor(pct)))
    out.append('<text x="10" y="%d" font-size="10" fill="#555">Numbers are %% of the gene\'s target bases (rounded down) where a '
               'somatic call is supportable by depth in both samples.</text>' % (height - 10))
    out.append('</svg>')
    return '\n'.join(out)


# ----------------------------------------------------------------------------------------------- report
def step_report(a):
    od = a.outdir
    sheet = read_sheet(a.samplesheet)
    order = display_order(sheet)
    p_bins, p_hist, p_gc, p_mat = (opt(os.path.join(od, f)) for f in
                                   ('genome_bins.tsv', 'genome_depth_hist.tsv', 'gc_bins.tsv', 'cds_depth_matrix.tsv.gz'))
    bins = {}
    if p_bins:
        for row in csv.DictReader(open(p_bins), delimiter='\t'):
            bins.setdefault(row['sample'], []).append((row['chrom'], int(row['bin_start']), fnum(row['mean']), fnum(row['median'])))
    gcb = {}
    if p_gc:
        for row in csv.DictReader(open(p_gc), delimiter='\t'):
            gcb[(row['chrom'], int(row['bin_start']))] = (fnum(row['gc']), float(row['n_frac']))
    hm = hist_metrics(p_hist, a.red, a.green) if p_hist else {}
    cuts = gc_cutoffs(gcb, a.gc_tail) if gcb else None
    a.gc_lo, a.gc_med, a.gc_hi = cuts or (0, 0, 0)
    if cuts:
        print('report: reference GC (autosomal %s bins) median %.1f%%; low/high cutoffs %.1f%% / %.1f%%'
              % (binlabel(a.binsize), a.gc_med * 100, a.gc_lo * 100, a.gc_hi * 100))
    gb = gc_bias(bins, gcb, a.gc_lo, a.gc_hi) if cuts else {}
    a.normal_min = a.red if a.normal_min is None else a.normal_min
    power = binom_power(a.power_vaf, a.power_alt)
    samples, genes, exon_order, g, e, p = cds_stats(p_mat, sheet, a.red, a.green, a.normal_min, power) if p_mat \
        else ([], [], [], {}, {}, {})
    sidx = dict((s, i) for i, s in enumerate(samples))

    # per-sample metrics
    metrics = {}
    for r in sheet:
        s = r['sample']
        m = dict(hm.get(s, {}))
        ratio = gb.get(s, {}).get('gc_ratio')
        m['gc_ratio'] = ratio
        if s in sidx:
            j = sidx[s]
            n = sum(g[x][j][0] for x in genes)
            m['driver_pct_ge_red'] = 100.0 * sum(g[x][j][2] for x in genes) / n if n else None
            m['driver_genes_below'] = [x for x in genes if g[x][j][0] and 100.0 * g[x][j][2] / g[x][j][0] < a.gene_warn]
        m['cov_status'] = grade(m.get('pct_ge_red'), a.genome_pass, a.genome_warn)
        m['gc_status'] = grade(abs(math.log(ratio, 2)) if ratio else None, a.gc_pass, a.gc_warn, higher_better=False)
        m['driver_status'] = grade(m.get('driver_pct_ge_red'), a.gene_pass, a.gene_warn)
        checks = [('genome', m['cov_status']), ('gc_bias', m['gc_status']), ('drivers', m['driver_status'])]
        m['status'] = max((c[1] for c in checks), key=lambda x: RANK[x])
        m['flags'] = ','.join('%s:%s' % c for c in checks if c[1] in ('WARN', 'FAIL')) or '-'
        metrics[s] = m

    cols = ['sample', 'patient', 'status', 'mean_depth', 'median_depth', 'pct_ge%dx' % a.red, 'pct_ge%dx' % a.green,
            'gc_ratio', 'driver_pct_ge%dx' % a.red, 'driver_genes_below_%g%%' % a.gene_warn, 'qc_status', 'qc_flags']
    with open(os.path.join(od, 'coverage_qc_metrics.tsv'), 'w') as o:
        o.write('\t'.join(cols) + '\n')
        for r in order:
            m = metrics[r['sample']]
            o.write('\t'.join([r['sample'], r['patient'], r['status'], fmt(m.get('mean_depth')), fmt(m.get('median_depth'), 0),
                               fmt(m.get('pct_ge_red')), fmt(m.get('pct_ge_green')), fmt(m.get('gc_ratio'), 3),
                               fmt(m.get('driver_pct_ge_red')), ','.join(m.get('driver_genes_below', [])) or '-',
                               m['status'], m['flags']]) + '\n')
    with open(os.path.join(od, 'coverage_qc_mqc.tsv'), 'w') as o:  # MultiQC custom content (general stats)
        o.write("# id: 'coverage_qc'\n# plot_type: 'generalstats'\n")
        o.write('Sample\tmedian_depth\tpct_ge%dx\tgc_ratio\tdriver_pct_ge%dx\n' % (a.red, a.red))
        for r in order:
            m = metrics[r['sample']]
            o.write('%s\t%s\t%s\t%s\t%s\n' % (r['sample'], fmt(m.get('median_depth'), 0), fmt(m.get('pct_ge_red')),
                                              fmt(m.get('gc_ratio'), 3), fmt(m.get('driver_pct_ge_red'))))

    patients = sorted(set(pt for pt, _ in p))
    pair_rows = []
    for pt in patients:
        n = sum(p[(pt, x)][0] for x in genes if (pt, x) in p)
        ok = sum(p[(pt, x)][1] for x in genes if (pt, x) in p)
        low = [x for x in genes if (pt, x) in p and p[(pt, x)][0] and 100.0 * p[(pt, x)][1] / p[(pt, x)][0] < a.gene_warn]
        pct = 100.0 * ok / n if n else None
        pair_rows.append((pt, pct, grade(pct, a.gene_pass, a.gene_warn), low))
    if p:
        with open(os.path.join(od, 'coverage_qc_pairs.tsv'), 'w') as o:
            o.write('patient\tdriver_pct_callable_T%dx_N%dx\tqc_status\tgenes_below_%g%%\n' % (a.red, a.normal_min, a.gene_warn))
            for pt, pct, st, low in pair_rows:
                o.write('%s\t%s\t%s\t%s\n' % (pt, fmt(pct), st, ','.join(low) or '-'))
        with open(os.path.join(od, 'cds_gene_coverage.tsv'), 'w') as o:
            o.write('sample\tgene\tbp\tmean\tpct_ge%dx\tpct_ge%dx\n' % (a.red, a.green))
            for s in samples:
                for x in genes:
                    n, tot, gr, gg = g[x][sidx[s]]
                    o.write('%s\t%s\t%d\t%s\t%s\t%s\n' % (s, x, n, fmt(tot / n if n else None), fmt(100.0 * gr / n if n else None),
                                                          fmt(100.0 * gg / n if n else None)))
        pairs_by_pt = {}
        for r in sheet:
            pairs_by_pt.setdefault(r['patient'], {})[r['status']] = r['sample']
        with open(os.path.join(od, 'cds_pair_gene.tsv'), 'w') as o:
            o.write('patient\tgene\tbp\ttumor_mean\tnormal_mean\tpct_callable_T%dx_N%dx\tdetection_power_vaf%g_alt%d\n'
                    % (a.red, a.normal_min, a.power_vaf, a.power_alt))
            for pt in patients:
                ts, ns = pairs_by_pt.get(pt, {}).get('tumor'), pairs_by_pt.get(pt, {}).get('normal')
                for x in genes:
                    if (pt, x) not in p:
                        continue
                    n, ok, pw = p[(pt, x)]
                    tm = g[x][sidx[ts]] if ts in sidx else None
                    nm = g[x][sidx[ns]] if ns in sidx else None
                    o.write('%s\t%s\t%d\t%s\t%s\t%s\t%s\n' % (pt, x, n, fmt(tm[1] / tm[0] if tm and tm[0] else None),
                                                              fmt(nm[1] / nm[0] if nm and nm[0] else None),
                                                              fmt(100.0 * ok / n if n else None), fmt(pw / n if n else None, 3)))
        with open(os.path.join(od, 'cds_exon_coverage.tsv'), 'w') as o:
            o.write('sample\tgene\texon\tchrom\tstart\tend\tbp\tmean\tmin\tpct_ge%dx\tpct_ge%dx\n' % (a.red, a.green))
            for s in samples:
                for ex in exon_order:
                    n, tot, gr, gg, mn, c, st, en = e[ex][sidx[s]]
                    o.write('%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%d\t%s\t%s\n' % (s, ex[0], ex[1], c, st, en, n, fmt(tot / n),
                                                                            mn, fmt(100.0 * gr / n), fmt(100.0 * gg / n)))

    # figures
    figs = []
    if bins:
        figs.append(('fig1_genome_coverage.svg', fig_genome(order, bins, hm, a)))
    if gb:
        figs.append(('fig2_gc_bias.svg', fig_gc(order, gb, metrics, a)))
    if genes:
        figs.append(('fig3_driver_genes_per_sample.svg', fig_genes(order, samples, genes, g, a)))
        figs.append(('fig4_driver_genes_callable_pairs.svg', fig_pairs(patients, genes, p, a)))
    for name, svg in figs:
        with open(os.path.join(od, name), 'w') as o:
            o.write(svg)

    # html
    def chip(st):
        return '<span class="chip" style="background:%s">%s</span>' % (STATUS_COL[st], st)

    trs = []
    for r in order:
        m = metrics[r['sample']]
        trs.append('<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s %s</td><td>%s %s</td><td>%s %s</td>'
                   '<td class="l">%s</td><td>%s</td></tr>'
                   % (html.escape(r['sample']), r['status'], fmt(m.get('mean_depth')), fmt(m.get('median_depth'), 0),
                      fmt(m.get('pct_ge_green')), fmt(m.get('pct_ge_red')), chip(m['cov_status']), fmt(m.get('gc_ratio'), 2),
                      chip(m['gc_status']), fmt(m.get('driver_pct_ge_red')), chip(m['driver_status']),
                      html.escape(', '.join(m.get('driver_genes_below', [])) or '-'), chip(m['status'])))
    prs = ''.join('<tr><td>%s</td><td>%s %s</td><td class="l">%s</td></tr>' % (html.escape(pt), fmt(pct), chip(st),
                                                                           html.escape(', '.join(low)) or '-')
                  for pt, pct, st, low in pair_rows)
    counts = dict((k, sum(1 for m in metrics.values() if m['status'] == k)) for k in ('PASS', 'WARN', 'FAIL'))
    page = """<!doctype html><html><head><meta charset="utf-8"><title>Coverage QC</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
body{{font-family:Helvetica,Arial,sans-serif;background:#fff;color:#222;margin:24px;max-width:1500px}}
h1{{font-size:22px;margin:0 0 4px}} h2{{font-size:17px;margin:28px 0 8px;border-bottom:1px solid #ddd;padding-bottom:4px}}
.sub{{color:#555;font-size:13px}} .fig{{overflow-x:auto;margin:8px 0 4px}}
table{{border-collapse:collapse;font-size:12px}} td,th{{border-bottom:1px solid #e4e4e4;padding:3px 8px;text-align:right;white-space:nowrap}}
th{{background:#f4f4f4;position:sticky;top:0}} td:first-child,th:first-child,.l{{text-align:left}}
.chip{{display:inline-block;color:#fff;border-radius:3px;padding:0 5px;font-size:10px;font-weight:bold}}
.note{{font-size:12.5px;color:#444;max-width:1000px;line-height:1.45}}
</style></head><body>
<h1>Coverage QC</h1>
<div class="sub">{n} samples, {np} pairs &middot; {date} &middot; PASS {p} / WARN {w} / FAIL {f}</div>
<h2>Per-sample QC</h2>
<table><tr><th>sample</th><th>type</th><th>mean</th><th>median</th><th>% &#8805;{g}x</th><th>% &#8805;{r}x (genome)</th>
<th>GC ratio</th><th>drivers % &#8805;{r}x</th><th>driver genes &lt;{gw}%</th><th>overall</th></tr>
{trs}</table>
<h2>Per-pair driver-gene callability</h2>
<table><tr><th>patient</th><th>% bases T&#8805;{r}x &amp; N&#8805;{r}x</th><th>genes &lt;{gw}% callable</th></tr>{prs}</table>
{figs}
<h2>Methods and thresholds</h2>
<div class="note">
<p><b>Genome coverage</b> comes from each sample's mosdepth windows (bin = {bs:,} bp; colour = median window depth in the bin; windows with
depth exactly 0 are treated as assembly gaps). Genome-wide metrics use autosomes only.
<b>Genome check:</b> % of autosomal bases &#8805;{r}x: PASS &#8805;{gp}%, WARN &#8805;{gwn}%, else FAIL.</p>
<p><b>GC bias</b>: each bin's mean depth divided by the sample's median bin depth, averaged in 1%-GC buckets (autosomal bins with &lt;10% N).
GC ratio = mean relative depth of the {gct}% most GC-rich bins (GC &#8805;{gch}%) over the {gct}% most GC-poor bins (GC &#8804;{gcl}%); cutoffs are quantiles of the reference's own autosomal bins (median GC {gcm}%), so they adapt to the reference and bin size. 1.0 = unbiased, whatever the genome's average GC.
<b>GC check:</b> |log2 ratio| PASS &#8804;{gcp}, WARN &#8804;{gcw}, else FAIL.</p>
<p><b>Driver genes</b>: samtools depth (MAPQ &#8805;{mq}, duplicates/secondary/QC-fail excluded) at canonical CDS exons of the gene list plus extra regions.
<b>Driver check:</b> % of target bases &#8805;{r}x: PASS &#8805;{gnp}%, WARN &#8805;{gnw}%, else FAIL. Pair callability counts bases where the tumor is &#8805;{r}x and the normal &#8805;{nmin}x; cds_pair_gene.tsv adds detection power (P(&#8805;{palt} alt reads) at VAF {pvaf}).</p>
<p>Overall status is the worst of the three checks. Thresholds are command-line options of <code>coverage_qc.py report</code>.</p>
</div></body></html>""".format(
        n=len(sheet), np=len(patients), date=datetime.date.today().isoformat(), p=counts['PASS'], w=counts['WARN'], f=counts['FAIL'],
        g=a.green, r=a.red, nmin=a.normal_min, palt=a.power_alt, pvaf='%g' % a.power_vaf, gw='%g' % a.gene_warn, trs='\n'.join(trs), prs=prs, bs=a.binsize, gp='%g' % a.genome_pass,
        gwn='%g' % a.genome_warn, gcp=a.gc_pass, gcw=a.gc_warn, gct='%g' % (a.gc_tail * 100), gch='%.1f' % (a.gc_hi * 100),
        gcl='%.1f' % (a.gc_lo * 100), gcm='%.1f' % (a.gc_med * 100), mq=a.mapq, gnp='%g' % a.gene_pass, gnw='%g' % a.gene_warn,
        figs='\n'.join('<h2>%s</h2><div class="fig">%s</div>' % (n.split('_', 1)[1][:-4].replace('_', ' ').capitalize(), s)
                       for n, s in figs))
    with open(os.path.join(od, 'coverage_qc_report.html'), 'w') as o:
        o.write(page)
    print('report: %s (%d figures); PASS %d / WARN %d / FAIL %d'
          % (os.path.join(od, 'coverage_qc_report.html'), len(figs), counts['PASS'], counts['WARN'], counts['FAIL']))


# ----------------------------------------------------------------------------------------------- cli
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='step')
    sp = {}
    for name in ('cds', 'depth', 'bins', 'gc', 'report'):
        sp[name] = sub.add_parser(name)
        sp[name].add_argument('--outdir', default='.')
    sp['cds'].add_argument('--gtf', help='GENCODE GTF.gz (CDS of Ensembl_canonical transcripts)')
    sp['cds'].add_argument('--bed', help='prebuilt target BED (chrom, start, end, gene, exon) instead of --gtf')
    sp['cds'].add_argument('--genes', required=True, help='comma-separated gene names')
    sp['cds'].add_argument('--extra-bed', help='extra regions: chrom, start, end, name, part')
    for name in ('depth', 'bins', 'report'):
        sp[name].add_argument('--samplesheet', required=True)
    for name in ('bins', 'gc', 'report'):
        sp[name].add_argument('--binsize', type=int, default=1000000)
    sp['gc'].add_argument('--fasta', required=True)
    r = sp['report']
    r.add_argument('--red', type=int, default=10, help='depth below this is red (default 10)')
    r.add_argument('--green', type=int, default=20, help='depth at/above this is green (default 20)')
    r.add_argument('--genome-pass', type=float, default=90, help='%% autosomal bases >= red for PASS (90)')
    r.add_argument('--genome-warn', type=float, default=80, help='... for WARN (80)')
    r.add_argument('--gc-pass', type=float, default=0.25, help='max |log2 GC ratio| for PASS (0.25)')
    r.add_argument('--gc-warn', type=float, default=0.5, help='... for WARN (0.5)')
    r.add_argument('--gc-tail', type=float, default=0.10,
                   help='fraction of reference bins at each GC extreme compared by the GC ratio (0.10 = lowest vs highest decile)')
    r.add_argument('--gene-pass', type=float, default=95, help='%% driver bases >= red for PASS (95)')
    r.add_argument('--gene-warn', type=float, default=85, help='... for WARN (85)')
    r.add_argument('--mapq', type=int, default=20, help='MAPQ used in the depth step (for the report text)')
    r.add_argument('--normal-min', type=int, default=None, help='normal depth needed for a callable base (default: --red)')
    r.add_argument('--power-vaf', type=float, default=0.25,
                   help='tumor VAF for the detection-power estimate (0.25 = clonal heterozygous at 50%% purity)')
    r.add_argument('--power-alt', type=int, default=3, help='alt reads needed to call a mutation in the power estimate (3)')
    a = ap.parse_args()
    if not a.step:
        ap.print_help()
        sys.exit(1)
    os.makedirs(a.outdir, exist_ok=True)
    {'cds': step_cds, 'depth': step_depth, 'bins': step_bins, 'gc': step_gc, 'report': step_report}[a.step](a)


if __name__ == '__main__':
    main()
