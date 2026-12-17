#!/usr/bin/env python3
"""
check_regenotyping.py - did a Re-genotyping run do what it should? Checks the joint VCF against its own inputs, per cell.

    python3 check_regenotyping.py --joint run.joint...vcf.gz --targets regenotyping_merged.interval_list \
        --gvcf-dir DIR --ptato-dir DIR [--jobs 4] [--out report.tsv] [--problems problems.tsv]

1. POSITIONS  the joint VCF has exactly one record for every base of the interval list.
2. PTATO      every variant that PTATO kept in a cell (*.ptato.filtered.vcf.gz, genotype not 0/0 or ./.) is still a variant in
              that cell in the joint VCF. Positions outside the interval list are counted apart.
3. GVCF       at every target base the joint genotype agrees with the cell's own gVCF: no-call only where the gVCF has no
              record, no reads or genotype quality 0; a call only where it has reads; the same read depth.

The folders are searched with all their sub-folders. Cells are matched by the sample name inside the files. Files must be local.
The gVCFs are read in full (this is the slow part; --jobs cells at a time), without bcftools, so that the check does not depend
on the tool that trimmed them. Needs python3 (standard library only), awk and gzip.

The screen and --out show COUNTS only. --problems writes the positions of the disagreements: patient data, keep it where the VCFs are.
Exit status: 0 = all checks pass, 1 = a check failed, 2 = the check itself could not be done.
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from array import array
from concurrent.futures import ThreadPoolExecutor

# Largest share of disagreements that still passes. Chosen by judgement, not derived from real runs: look at the counts too.
MAX_PTATO_LOST = 0.01
MAX_GVCF_DISAGREE = 0.01

NOCALL, HOMREF, VARIANT = 0, 1, 2

# Prints, for one gVCF, the records that overlap a target: CHROM POS END REF ALT FORMAT SAMPLE. Targets: sorted by contig and position.
AWK = r'''
BEGIN { FS = "\t"; while ((getline line < targets) > 0) { split(line, t, "\t"); c = t[1]; pos[c, ++n[c]] = t[2] + 0 } }
/^#/ { next }
$1 != chrom { chrom = $1; i = 1; m = n[chrom] + 0 }
{ if (i > m) next
  start = $2 + 0
  while (i <= m && pos[chrom, i] < start) i++
  if (i > m) next
  if (match($8, /(^|;)END=[0-9]+/)) { e = substr($8, RSTART, RLENGTH); sub(/^;?END=/, "", e); end = e + 0 } else end = start + length($4) - 1
  if (pos[chrom, i] <= end) print $1, start, end, $4, $5, $9, $10 }
'''


def die(text):
    print('ERROR: ' + text, file=sys.stderr)
    sys.exit(2)


def find(folder, endings):
    hits = []
    for base, _dirs, names in os.walk(folder, followlinks=True):
        hits += [os.path.join(base, n) for n in names if n.endswith(endings)]
    return sorted(hits)


def sample_names(path):
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#CHROM'):
                return line.rstrip('\n').split('\t')[9:]
            if not line.startswith('#'):
                break
    die('%s has no #CHROM line' % path)


def alleles_of(gt):
    """'0|1' -> (0, 1); a missing allele is -1"""
    return tuple(-1 if a in ('.', '') else int(a) for a in gt.replace('|', '/').split('/'))


def classify(gt):
    if not gt or min(gt) < 0:
        return NOCALL
    return VARIANT if max(gt) > 0 else HOMREF


def simplest(ref, alt):
    """Same change, shortest spelling: a joint record with a longer REF writes the same allele differently."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return ref, alt


def number(text):
    return int(text) if text and text.isdigit() else 0


def read_targets(path):
    bases = {}
    with (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)) as fh:
        for line in fh:
            if line.startswith('@') or not line.strip():
                continue
            c = line.split('\t')
            bases.setdefault(c[0], set()).update(range(int(c[1]), int(c[2]) + 1))
    if not bases:
        die('%s has no intervals' % path)
    return bases


class Joint:
    """The joint VCF in memory: per record REF / ALT, per cell the two alleles and the depth."""

    def __init__(self, path, targets):
        self.index, self.alleles = {}, []
        self.extra = self.duplicate = 0
        self.samples = sample_names(path)
        if len(set(self.samples)) != len(self.samples):
            die('the joint VCF has the same sample name twice')
        self.gt = [(array('h'), array('h')) for _ in self.samples]
        self.dp = [array('i') for _ in self.samples]
        with gzip.open(path, 'rt') as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                c = line.rstrip('\n').split('\t')
                key = (c[0], int(c[1]))
                if key[1] not in targets.get(key[0], ()):
                    self.extra += 1
                    continue
                if key in self.index:
                    self.duplicate += 1
                    continue
                self.index[key] = len(self.alleles)
                self.alleles.append([c[3]] + ([] if c[4] == '.' else c[4].split(',')))
                fmt = c[8].split(':')
                i_gt, i_dp = fmt.index('GT'), (fmt.index('DP') if 'DP' in fmt else None)
                for k, text in enumerate(c[9:]):
                    f = text.split(':')
                    g = alleles_of(f[i_gt])
                    self.gt[k][0].append(g[0])
                    self.gt[k][1].append(g[-1])
                    self.dp[k].append(number(f[i_dp]) if i_dp is not None and i_dp < len(f) else 0)

    def call(self, k, row):
        return self.gt[k][0][row], self.gt[k][1][row]


def check_ptato(path, sample, joint, targets, seen, count, problems):
    names = sample_names(path)
    column = 9 + names.index(sample)
    k = joint.samples.index(sample)
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            fmt = c[8].split(':')
            gt = alleles_of(c[column].split(':')[fmt.index('GT')]) if 'GT' in fmt else ()
            if classify(gt) != VARIANT:
                count['not_variant_in_ptato'] += 1        # a row kept because of another cell
                continue
            alts = [c[3]] + c[4].split(',')
            key = (c[0], int(c[1]))
            wanted = {simplest(c[3], alts[a]) for a in gt if a > 0}
            if (key, tuple(sorted(wanted))) in seen:      # the same cell can be in several PTATO batches (germline control)
                continue
            seen.add((key, tuple(sorted(wanted))))
            if key[1] not in targets.get(key[0], ()):
                count['ptato_outside_targets'] += 1
                continue
            count['ptato'] += 1
            row = joint.index.get(key)
            if row is None:
                result = 'ptato_no_record'
            else:
                call = joint.call(k, row)
                kind = classify(call)
                if kind == VARIANT:
                    al = joint.alleles[row]
                    here = {simplest(al[0], al[a]) for a in call if a > 0}
                    result = 'ptato_kept' if wanted & here else 'ptato_other_allele'
                else:
                    result = 'ptato_now_homref' if kind == HOMREF else 'ptato_now_nocall'
            count[result] += 1
            if result != 'ptato_kept':
                problems.append((sample, key[0], key[1], result))


def check_gvcf(path, sample, joint, targets, target_file, count, problems):
    k = joint.samples.index(sample)
    best = {}           # target -> (start, END, REF, GT class, depths, GQ): the record that starts last is the one that describes the base
    cmd = 'gzip -dc -- "$1" | awk -v OFS="\t" -v targets="$2" "$3"'
    run = subprocess.Popen(['bash', '-o', 'pipefail', '-c', cmd, 'bash', path, target_file, AWK], stdout=subprocess.PIPE, text=True,
                           env=dict(os.environ, LC_ALL='C'))
    for line in run.stdout:
        c = line.rstrip('\n').split('\t')
        start, end = int(c[1]), int(c[2])
        v = dict(zip(c[5].split(':'), c[6].split(':')))
        here = targets[c[0]]
        record = (start, end, c[3], classify(alleles_of(v.get('GT', '.'))), {number(v.get('DP')), number(v.get('MIN_DP', v.get('DP')))},
                  number(v.get('GQ')))
        span = range(start, end + 1)
        for p in (span if len(span) <= len(here) else [q for q in here if start <= q <= end]):
            if p in here and ((c[0], p) not in best or best[(c[0], p)][0] <= start):
                best[(c[0], p)] = record
    if run.wait() != 0:
        raise RuntimeError('%s could not be read to the end (truncated copy?)' % path)

    for key, row in joint.index.items():
        kind, depth = classify(joint.call(k, row)), joint.dp[k][row]
        count['positions'] += 1
        count[('joint_nocall', 'joint_homref', 'joint_variant')[kind]] += 1
        rec = best.get(key)
        result = None
        if rec is None or max(rec[4]) == 0:
            count['gvcf_no_reads'] += 1
            if kind != NOCALL:
                result = 'call_without_reads'
        else:
            start, _end, ref, gkind, depths, gq = rec
            if gq == 0 and gkind != VARIANT:
                count['gvcf_gq0'] += 1                    # reads, but nothing can be concluded: either answer is fine
            elif start < key[1] and len(ref) > 1:
                count['inside_deletion'] += 1             # several records describe this base: not judged
            else:
                count['judged'] += 1
                if kind == NOCALL:
                    result = 'nocall_but_gvcf_has_data'
                elif gkind == VARIANT and kind == HOMREF:
                    result = 'variant_became_homref'
                elif gkind == HOMREF and kind == VARIANT:
                    result = 'homref_became_variant'
                elif depth not in depths:
                    result = 'depth_differs'
        if result:
            count[result] += 1
            problems.append((sample, key[0], key[1], result))


COLUMNS = ['positions', 'joint_variant', 'joint_homref', 'joint_nocall',
           'ptato', 'ptato_kept', 'ptato_other_allele', 'ptato_now_homref', 'ptato_now_nocall', 'ptato_no_record', 'ptato_outside_targets',
           'judged', 'nocall_but_gvcf_has_data', 'variant_became_homref', 'homref_became_variant', 'depth_differs', 'call_without_reads',
           'gvcf_no_reads', 'gvcf_gq0', 'inside_deletion']
GVCF_BAD = ['nocall_but_gvcf_has_data', 'variant_became_homref', 'homref_became_variant', 'depth_differs', 'call_without_reads']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--joint', required=True, help='joint VCF of the Re-genotyping run (.vcf.gz)')
    ap.add_argument('--targets', required=True, help='interval list given to the run')
    ap.add_argument('--gvcf-dir', required=True, help='folder with the genome-wide <sample>.g.vcf.gz files')
    ap.add_argument('--ptato-dir', required=True, help='folder with the *.snvs / *.indels.ptato.filtered.vcf.gz files')
    ap.add_argument('--jobs', type=int, default=4, help='gVCFs read at the same time (default 4)')
    ap.add_argument('--out', help='write the per-cell counts to this TSV')
    ap.add_argument('--problems', help='write the disagreeing positions to this TSV (patient data)')
    a = ap.parse_args()
    for path in (a.joint, a.targets, a.gvcf_dir, a.ptato_dir):
        if not os.path.exists(path):
            die('not found: ' + path)

    targets = read_targets(a.targets)
    n_targets = sum(len(v) for v in targets.values())
    joint = Joint(a.joint, targets)
    missing = n_targets - len(joint.index)
    cells = joint.samples
    count = {s: dict.fromkeys(COLUMNS + ['not_variant_in_ptato'], 0) for s in cells}
    problems = {s: [] for s in cells}
    failed, incomplete = [], []

    print('1. POSITIONS')
    print('   target bases %d, with a record %d, missing %d, duplicate records %d, records outside the targets %d'
          % (n_targets, len(joint.index), missing, joint.duplicate, joint.extra))
    ok = missing == joint.duplicate == joint.extra == 0
    print('   ' + ('PASS' if ok else 'FAIL'))
    if not ok:
        failed.append('positions')
    if not joint.index:
        die('no record of the joint VCF is at a target position (other contig names, or the wrong interval list?)')

    # --- PTATO
    seen, files = {s: set() for s in cells}, {s: 0 for s in cells}
    for path in find(a.ptato_dir, ('.snvs.ptato.filtered.vcf.gz', '.indels.ptato.filtered.vcf.gz')):
        for s in set(sample_names(path)) & set(cells):
            # a VCF with several samples belongs to the cell its folder or file is named after
            if len(sample_names(path)) > 1 and s not in os.path.basename(path).split('.') and s != os.path.basename(os.path.dirname(path)):
                continue
            files[s] += 1
            check_ptato(path, s, joint, targets, seen[s], count[s], problems[s])
    total = sum(count[s]['ptato'] for s in cells)
    kept = sum(count[s]['ptato_kept'] for s in cells)
    without = [s for s in cells if not files[s]]
    print('2. PTATO')
    print('   PTATO variants at target positions %d, still the same variant %d (%.2f%%)' % (total, kept, 100 * kept / total if total else 0))
    print('   other allele %d, now 0/0 %d, now no-call %d, no record %d; not in the interval list %d' % tuple(
        sum(count[s][c] for s in cells) for c in ('ptato_other_allele', 'ptato_now_homref', 'ptato_now_nocall', 'ptato_no_record', 'ptato_outside_targets')))
    if without:
        print('   no PTATO file for: ' + ', '.join(without))
        incomplete.append('PTATO (%d cells without files)' % len(without))
    bad_cells = [s for s in cells if count[s]['ptato'] and 1 - count[s]['ptato_kept'] / count[s]['ptato'] > MAX_PTATO_LOST]
    outside = sum(count[s]['ptato_outside_targets'] for s in cells)
    if not total:
        die('no PTATO variant to check under %s' % a.ptato_dir)
    if outside:
        print('   the interval list misses PTATO variants of these cells: is it the list made from this PTATO output?')
    ok = not bad_cells and not outside
    print('   ' + ('PASS' if ok else 'FAIL') + (': more than %g%% lost in %s' % (100 * MAX_PTATO_LOST, ', '.join(bad_cells)) if bad_cells else ''))
    if not ok:
        failed.append('PTATO')

    # --- gVCFs
    gvcfs = {}
    for path in find(a.gvcf_dir, ('.g.vcf.gz',)):
        names = sample_names(path)
        if len(names) == 1 and names[0] in count and not os.path.basename(path).endswith('.trimmed.g.vcf.gz'):
            gvcfs.setdefault(names[0], path)
    print('3. GVCF', flush=True)
    without = [s for s in cells if s not in gvcfs]
    if not gvcfs:
        die('no gVCF of these cells under %s' % a.gvcf_dir)
    target_file = None
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
        target_file = fh.name
        for c in sorted(targets):
            fh.writelines('%s\t%d\n' % (c, p) for p in sorted(targets[c]))
    try:
        with ThreadPoolExecutor(max(1, a.jobs)) as pool:
            jobs = {s: pool.submit(check_gvcf, p, s, joint, targets, target_file, count[s], problems[s]) for s, p in gvcfs.items()}
            for i, s in enumerate(jobs, 1):
                jobs[s].result()
                print('   read %d of %d gVCFs' % (i, len(jobs)), file=sys.stderr, flush=True)
    except RuntimeError as e:
        die(str(e))
    finally:
        os.unlink(target_file)
    tot = {c: sum(count[s][c] for s in cells) for c in COLUMNS}
    print('   genotypes %d; compared %d; gVCF without reads %d; genotype quality 0 (either answer is fine) %d; inside a deletion (not judged) %d'
          % (tot['positions'], tot['judged'], tot['gvcf_no_reads'], tot['gvcf_gq0'], tot['inside_deletion']))
    print('   disagreements: ' + ', '.join('%s %d' % (c.replace('_', ' '), tot[c]) for c in GVCF_BAD))
    if without:
        print('   no gVCF for: ' + ', '.join(without))
        incomplete.append('gVCF (%d cells without a file)' % len(without))
    share = {s: sum(count[s][c] for c in GVCF_BAD) / max(1, count[s]['judged'] + count[s]['gvcf_no_reads']) for s in gvcfs}
    bad_cells = [s for s in gvcfs if share[s] > MAX_GVCF_DISAGREE]
    print('   ' + ('PASS' if not bad_cells else 'FAIL: more than %g%% disagree in %s' % (100 * MAX_GVCF_DISAGREE, ', '.join(bad_cells))))
    if bad_cells:
        failed.append('gVCF')

    print('\nPER CELL\n%-20s %9s %9s %9s %9s %11s %11s' % ('sample', 'variant', '0/0', 'no-call', 'PTATO', 'PTATO kept', 'gVCF agrees'))
    for s in cells:
        n = count[s]
        print('%-20s %9d %9d %9d %9d %11s %11s' % (s, n['joint_variant'], n['joint_homref'], n['joint_nocall'], n['ptato'],
              '%.2f%%' % (100 * n['ptato_kept'] / n['ptato']) if n['ptato'] else '-', '%.2f%%' % (100 * (1 - share[s])) if s in share else '-'))
    if a.out:
        with open(a.out, 'w') as fh:
            fh.write('\t'.join(['sample'] + COLUMNS) + '\n')
            fh.writelines('\t'.join([s] + [str(count[s][c]) for c in COLUMNS]) + '\n' for s in cells)
    if a.problems:
        with open(a.problems, 'w') as fh:
            fh.write('sample\tchrom\tpos\tproblem\n')
            fh.writelines('%s\t%s\t%d\t%s\n' % p for s in cells for p in problems[s])
    print()
    if failed:
        print('RESULT: FAIL (%s)' % ', '.join(failed))
    elif incomplete:
        print('RESULT: INCOMPLETE - nothing wrong found, but not everything was checked: ' + '; '.join(incomplete))
    else:
        print('RESULT: PASS')
    sys.exit(1 if failed else 2 if incomplete else 0)


if __name__ == '__main__':
    main()
