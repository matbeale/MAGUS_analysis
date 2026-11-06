#!/usr/bin/env python3
"""
understandingGubbins v2.1 - parse the recombination output of Gubbins.

Single-file Python 3 tool (formerly the understandingGubbins driver plus the
gubbins_parser.py module, now combined). It can:

  * generate a recombination-masked alignment (e.g. for BEAST)   [-a -b]
  * write hotspot / missing-data tables for iCANDY               [--hotspot --missingplot]
  * write a region/taxa/gene table                               [--table]
  * report recombination block statistics                        [--blocksize]
  * score / position genes by recombination                      [-g --genepos]

Originally by James Hadfield (https://github.com/jameshadfield/understandingGubbins).
The tabfile-merge/compare output (-m, --mergemethod, --brewer, --colours) and the
brewer2mpl dependency have been removed.
"""

import argparse
import os
import re
import sys
from pprint import pprint

import numpy as np
import scipy.stats
from Bio import SeqIO
from Bio.Seq import Seq

__version__ = "2.1"


# --------------------------------------------------------------------------- #
#  Parsing / data classes
# --------------------------------------------------------------------------- #

class RecBase(object):
    """Helpers shared by Rec. Not meant to be instantiated directly."""

    def __init__(self):
        pass

    def _create_breakpoint_hash(self, DB):
        """Two hashes counting region starts (x1) and ends (x2). Speeds up plots."""
        HSplus, HSminus = {}, {}
        for region in DB:
            HSplus[region['x1']] = HSplus.get(region['x1'], 0) + 1
            HSminus[region['x2']] = HSminus.get(region['x2'], 0) + 1
        return HSplus, HSminus

    def hotspot_plot(self, outfile, genome_length):
        """Write a per-base recombination-count table (iCANDY .plot file)."""
        if not genome_length:
            sys.exit("ERROR: --hotspot requires -l (genome length).")
        gl = int(genome_length)
        HSplus, HSminus = self._create_breakpoint_hash(self.regions)
        count = 0
        with open(outfile, 'w') as fh:
            fh.write("#BASE\tR_COUNT\n")
            for pos in range(1, gl):
                if pos in HSplus:
                    count += HSplus[pos]
                if pos in HSminus:
                    count -= HSminus[pos]
                fh.write("{}\t{}\n".format(pos, count))

    def report_block_stats(self, regions):
        print("Recombination blocks identified: {}".format(len(regions)))
        if not regions:
            print("  (no recombination blocks to summarise)")
            return
        lens = [abs(x['x2'] - x['x1']) + 1 for x in regions]  # inclusive coords
        meanLen = int(np.mean(lens))
        print("Mean block size: {}bp".format(meanLen))
        if len(lens) >= 2:
            ci = scipy.stats.norm.interval(0.95, loc=meanLen, scale=scipy.stats.sem(lens))
            print("95% CI: {}bp - {}bp".format(int(ci[0]), int(ci[1])))
        else:
            print("95% CI: n/a (need >= 2 blocks)")

    def report_r_m_p_theta(self):
        pass


class Rec(RecBase):
    def __init__(self, tabfile):
        super(Rec, self).__init__()
        self.regions, self.missing_data_regions = self._parse_tabfile(tabfile)
        # self.missing_data_regions is None unless gubbins was run with -G
        self.regions_by_taxa_unmerged = self._associate_regions_with_taxa()
        self.tabfile = str(tabfile)
        self.taxa = set()
        for r in self.regions:
            for t in r['taxa']:
                self.taxa.add(t)
        # Taxa filter requested via --taxa (None => no subsetting). Used by RecAln so
        # that clean genomes are kept/dropped according to the user's request rather
        # than according to which taxa happen to have recombination.
        self.subset_taxalist = None
        self.subset_invert = False

    def subset_taxa(self, taxalistfile, invert):
        taxalist = []
        with open(taxalistfile, 'r') as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                taxalist.append(line.strip())
        print("Num in taxalist: {}".format(len(taxalist)))
        # Remember the requested filter so RecAln can apply it to clean genomes too.
        self.subset_taxalist = set(taxalist)
        self.subset_invert = invert
        oldregions = self.regions
        self.regions = []
        for region in oldregions:
            if invert:
                newtaxa = [x for x in region['taxa'] if x not in taxalist]
            else:
                newtaxa = [x for x in region['taxa'] if x in taxalist]
            if newtaxa:
                region['taxa'] = newtaxa
                self.regions.append(region)
        self.regions_by_taxa_unmerged = self._associate_regions_with_taxa()

    def _parse_tabfile(self, tabfile):
        lines = open(tabfile).read().splitlines()
        regions = []
        MDregions = []
        for block in self._generate_blocks_from_lines(lines):
            # newer gubbins encodes "missing data" as blocks; separate those out.
            # (py3: filter() returns an always-truthy iterator, so use any())
            if any('missing data' in x for x in block):
                MDregions.append(self._parse_missing_data_block(block))
            else:
                regions.append(self._parse_block(block))
        if MDregions:
            return regions, MDregions
        return regions, None

    def _generate_blocks_from_lines(self, text):
        """'misc_feature' separates blocks; yields a list of lines per block."""
        buff = []
        for line in text:
            if 'misc_feature' in line and buff != []:
                yield buff
                buff = [line]
            else:
                buff.append(line)
        if buff:
            yield buff

    def _parse_block(self, block):
        """Turn a block (list of lines) into a hash of salient features."""
        h = {'colour': None, 'x1': None, 'x2': None, 'taxa': None, 'SNPs': None,
             'SNPratio': None, 'log': None, 'pvalue': None, 'nodeFrom': None,
             'nodeTo': None, 'numTaxa': None}
        for line in block:
            if "misc_feature" in line:
                h['x1'] = int(line.split()[2].split('..')[0])
                h['x2'] = int(line.split('..')[1].split()[0])
                if h['x1'] > h['x2']:
                    h['x1'], h['x2'] = h['x2'], h['x1']
            elif "colour" in line:
                try:
                    h['colour'] = int(line.split('=')[1])
                except ValueError:
                    h['colour'] = 1
            elif "node" in line:
                if '"' in line:
                    h['nodeFrom'] = line.split('"')[1].split('->')[0]
                    h['nodeTo'] = line.split('->')[1].split('"')[0]
            elif "SNP_count" in line:
                h['SNPs'] = int(line.split('=')[1].strip('"'))
            elif "neg_log_likelihood" in line:
                h['log'] = float(line.split('=')[1].strip('"'))
            elif "ecombination_to_background_SNP_ratio" in line:
                h['SNPratio'] = float(line.split('=')[1])
            elif "pvalue" in line:
                h['log'] = float(line.split('=')[1])
            elif "taxa" in line:
                taxa_bit = line.split('"')[1]
                if taxa_bit.count(','):       # simon's version
                    h['taxa'] = [x.strip() for x in taxa_bit.split(',')]
                else:                          # run_gubbins
                    h['taxa'] = [x.strip() for x in taxa_bit.split()]
                h['numTaxa'] = len(h['taxa'])
        if not (h['x1'] and h['x2'] and h['numTaxa']):
            print("WARNING: POORLY FORMED BLOCK PARSED...")
            pprint(block)
            pprint(h)
        return h

    def _parse_missing_data_block(self, block):
        h = {'colour': None, 'x1': None, 'x2': None, 'taxa': None}
        for line in block:
            if "misc_feature" in line:
                h['x1'] = int(line.split()[2].split('..')[0])
                h['x2'] = int(line.split('..')[1].split()[0]) + 1  # hack; simon to fix in gubbins
                if h['x1'] > h['x2']:
                    h['x1'], h['x2'] = h['x2'], h['x1']
            elif "colour" in line:
                h['colour'] = int(line.split('=')[1])
            elif "taxa" in line:
                h['taxa'] = [x.strip().strip('"') for x in line.split('=')[1].split(',')]
        if not (h['x1'] and h['x2'] and h['taxa']):
            print("WARNING: POORLY FORMED MISSING DATA BLOCK PARSED...")
            pprint(block)
            pprint(h)
        return h

    def _associate_regions_with_taxa(self):
        """regions -> {taxon: [{x1, x2, colour}, ...]}."""
        regions_by_taxa = {}
        for region in self.regions:
            for taxa in region['taxa']:
                regions_by_taxa.setdefault(taxa, []).append(
                    {"x1": region['x1'], "x2": region['x2'], "colour": region['colour']})
        return regions_by_taxa

    def append_genes_into_regions(self, geneDB, key_name='name', backup_key_name='locus_tag'):
        """geneDB: list of dicts with keys x1, x2, name (and locus_tag).

        A gene is listed if it overlaps the region at all (inclusive coords),
        including a gene that spans the whole region. Names are unique, in
        genomic order. Also records, per name, (bp of the gene inside the region,
        gene length) in region['gene_coverage']; if several features share a
        name (e.g. a gene and its CDS), the best-covered one is kept.
        """
        genes = sorted(geneDB, key=lambda k: k['x1'])
        for idx, region in enumerate(self.regions):
            names, cover = [], {}
            for gene in genes:
                if gene['x1'] > region['x2']:
                    break  # genes are sorted by x1, so no later gene can overlap
                if gene['x2'] >= region['x1']:
                    name = "unknown gene"
                    if gene[key_name]:
                        name = gene[key_name]
                    elif gene[backup_key_name]:
                        name = gene[backup_key_name]
                    overlap = min(region['x2'], gene['x2']) - max(region['x1'], gene['x1']) + 1
                    length = gene['x2'] - gene['x1'] + 1
                    if name not in cover:
                        names.append(name)
                    if name not in cover or overlap * cover[name][1] > cover[name][0] * length:
                        cover[name] = (overlap, length)
            self.regions[idx]['genes'] = names
            self.regions[idx]['gene_coverage'] = cover
        return True

    def merge_regions(self, method='collapsed', colour=2):
        """Collapse each taxon's regions into presence/absence blocks.

        Only the 'collapsed' method is supported (the heat/overlap colour methods,
        which depended on brewer2mpl, were removed). RecAln uses this to decide
        which positions to mask.
        """
        if method != 'collapsed':
            raise ValueError("Only the 'collapsed' merge method is supported "
                             "(heat/overlap colour merging was removed).")
        self.regions_merged_method = method
        self.regions_merged = {taxa: [] for taxa in self.regions_by_taxa_unmerged}
        print("merging tabfile {} (method={})".format(self.tabfile, method))
        for taxa in self.regions_merged:
            rOpen, rClose = self._create_breakpoint_hash(self.regions_by_taxa_unmerged[taxa])
            endpoint = max(rClose.keys()) + 1
            for region in self._generate_collapsed_regions(rOpen, rClose, endpoint, int(colour)):
                self.regions_merged[taxa].append(region)

    def _generate_collapsed_regions(self, rOpen, rClose, endpoint, colour):
        """Yield merged presence blocks wherever any recombination region exists."""
        state = 0
        region_start = 0
        for pos in range(0, endpoint):
            state_on_entry = state
            if pos in rOpen:
                state += rOpen[pos]
            if pos in rClose:
                state -= rClose[pos]
            if state_on_entry == 0 and state != 0:
                region_start = pos
            elif state == 0 and state_on_entry != 0:
                yield {'x1': region_start, 'x2': pos, 'colour': colour}

    def merged_union_regions(self, colour=2):
        """Collapse ALL recombination regions across every taxon into a single set
        of non-overlapping blocks, ignoring which tips each region was reported in.
        Used by the --maskall mode to mask every reported region in every tip.
        """
        if not self.regions:
            return []
        rOpen, rClose = self._create_breakpoint_hash(self.regions)
        endpoint = max(rClose.keys()) + 1
        return list(self._generate_collapsed_regions(rOpen, rClose, endpoint, int(colour)))

    def missing_data_plot(self, outfile, genome_length, num_taxa, inverse):
        if self.missing_data_regions is None:
            print("No missing-data blocks found in this tabfile; skipping --missingplot. "
                  "(Missing-data blocks are only present if gubbins was run with -G.)")
            return
        if not genome_length or not num_taxa:
            sys.exit("ERROR: --missingplot requires both -l (genome length) and -n (num taxa).")
        gl = int(genome_length)
        nt = int(num_taxa)
        HSplus, HSminus = self._create_breakpoint_hash(self.missing_data_regions)
        count = 0
        with open(outfile, 'w') as fh:
            fh.write("#BASE\tMISSING\n")
            for pos in range(1, gl):
                if pos in HSplus:
                    count += HSplus[pos]
                if pos in HSminus:
                    count -= HSminus[pos]
                frac = float(count) / nt
                if inverse:
                    frac = 1 - frac
                if frac > 0:
                    fh.write("{}\t{:.2f}\n".format(pos, frac))


# --------------------------------------------------------------------------- #
#  Recombination-masked alignment
# --------------------------------------------------------------------------- #

class RecAln(object):
    """Produce a recombination-masked alignment (e.g. for BEAST)."""

    def __init__(self, rec, alignfile):
        self.rec = rec
        self.alnfile = alignfile
        self.rec.merge_regions('collapsed')
        self.records = []  # holds the SeqRecords
        # Keep EVERY genome from the input alignment, not just those that happen to
        # have recombination. A clean genome simply has nothing masked. If --taxa
        # subsetting was requested, honour that filter against the user's list so
        # clean genomes in the requested set are still kept (and excluded ones
        # dropped) - the old "taxa with recombination" filter dropped any genome
        # lacking recombination.
        subset = getattr(self.rec, 'subset_taxalist', None)
        invert = getattr(self.rec, 'subset_invert', False)
        with open(alignfile, 'r') as fh:
            for record in SeqIO.parse(fh, "fasta"):
                if subset is not None:
                    in_subset = record.id in subset
                    if invert and in_subset:
                        continue  # --invert: drop the listed taxa
                    if not invert and not in_subset:
                        continue  # include only the listed taxa
                self.records.append(record)

        # Diagnose name matching: masking keys on an EXACT match between a FASTA
        # record id and an EMBL /taxa= name. If they don't line up, blocks silently
        # find no tip to mask. Warn loudly rather than failing quietly. This is the
        # classic case where iqtree/gubbins relabel tip names (e.g. rewriting '.', '-'
        # or '|' in names), so the EMBL labels differ from the original alignment.
        aln_ids = set(r.id for r in self.records)
        embl_taxa = set(self.rec.regions_by_taxa_unmerged.keys())
        matched = embl_taxa & aln_ids
        unmatched = sorted(embl_taxa - aln_ids)
        print("Name check: {}/{} EMBL taxa match an alignment sequence id".format(
            len(matched), len(embl_taxa)))

        # Assess the match rate ignoring 'Reference', a pseudo-tip gubbins often adds:
        # it can match on its own and mask the genuine problem on the real samples.
        real_taxa = embl_taxa - {"Reference"}
        real_matched = matched - {"Reference"}
        rate = (len(real_matched) / len(real_taxa)) if real_taxa else 1.0

        if real_taxa and rate < 0.10:
            ex_embl = ", ".join(sorted(real_taxa - aln_ids)[:5])
            ex_aln = ", ".join(sorted(aln_ids)[:5])
            print("  " + "!" * 70)
            print("  WARNING: only {}/{} ({:.0f}%) of EMBL sample taxa match an alignment".format(
                len(real_matched), len(real_taxa), 100 * rate))
            print("  sequence. Masking will do little or nothing. This almost always means")
            print("  the tip labels were RENAMED (e.g. by iqtree/gubbins rewriting '.', '-'")
            print("  or '|' in names), so the EMBL names differ from the alignment headers.")
            print("    EMBL sample names (examples): {}".format(ex_embl))
            print("    alignment sequence ids (examples): {}".format(ex_aln))
            print("    -> rename the alignment headers (or EMBL labels) so they match")
            print("       exactly, then re-run. Matching is on the FASTA header's first token.")
            print("  " + "!" * 70)
        elif unmatched:
            ex_embl = ", ".join(unmatched[:5])
            print("  WARNING: {} EMBL taxa have no matching sequence in the alignment "
                  "and will NOT be masked.".format(len(unmatched)))
            print("    unmatched EMBL taxa (examples): {}".format(ex_embl))
            print("    -> matching is exact on the FASTA header's first token; check for "
                  "name differences (suffixes, prefixes, or a different alignment file).")

        # Specific, common cause: iqtree (within gubbins) rewrites '#' as '_' in tip
        # labels, so 'lane_1#2' in the alignment appears as 'lane_1_2' in the EMBL.
        # Warn explicitly (but carry on) when that explains the unmatched taxa.
        hash_renamed = {r.replace('#', '_'): r for r in aln_ids if '#' in r}
        hash_hits = [t for t in unmatched if t in hash_renamed]
        if hash_hits:
            print("  " + "!" * 70)
            print("  WARNING: {} of {} unmatched EMBL taxa WOULD match an alignment id if "
                  "'#' were".format(len(hash_hits), len(unmatched)))
            print("  replaced by '_'. iqtree/gubbins rewrites '#' to '_' in tip names, so")
            print("  these samples will NOT be masked as things stand.")
            print("    e.g. alignment '{}' vs EMBL '{}'".format(
                hash_renamed[hash_hits[0]], hash_hits[0]))
            print("    -> replace '#' with '_' in the alignment headers, then re-run.")
            print("  " + "!" * 70)

    def _blocks_for(self, record_id):
        """Recombination blocks to mask for one tip. In the default mode these are
        the blocks reported for that tip; in --maskall mode they are the union of
        all reported regions (the same set for every tip)."""
        if getattr(self, 'mask_all', False):
            return self._union_blocks
        return self.rec.regions_merged.get(record_id, [])

    def set_alignment_for_BEAST(self, gapchar='N', mask_all=False):
        # mask_all=False (default): mask each tip's own reported recombination only.
        # mask_all=True: mask the union of ALL reported regions in every tip.
        if len(gapchar) != 1:
            sys.exit("ERROR: --gapchar must be a single character (got '{}').".format(gapchar))
        self.mask_all = mask_all
        self._union_blocks = self.rec.merged_union_regions() if mask_all else None
        if mask_all:
            print("Removing recombination from the alignment "
                  "(--maskall: masking all {} reported regions in every tip)".format(
                      len(self._union_blocks)))
        else:
            print("Removing recombination from the alignment (per-tip)")
        for idx, record in enumerate(self.records):
            # Work on a list of chars (mutable + Biopython-version-independent;
            # Seq.tomutable()/MutableSeq.toseq() were removed in Biopython 1.79).
            chars = list(str(record.seq))
            startinglen = len(chars)
            blocksprocessed = 0
            for block in self._blocks_for(record.id):
                # Block coords are 1-based inclusive (as in the gubbins EMBL/GFF);
                # Python slices are 0-based, end-exclusive, so x1..x2 -> [x1 - 1 : x2].
                # Clamp to the sequence so an out-of-range block (e.g. coords from a
                # different reference) can't grow the record and break the alignment.
                start = max(0, block['x1'] - 1)
                end = min(len(chars), block['x2'])
                if end <= start:
                    continue
                chars[start:end] = gapchar * (end - start)  # equal-length replacement
                blocksprocessed += 1
            if len(chars) != startinglen:  # clamped => should never trip; warn if it ever does
                print("WARNING: length changed for {} ({} -> {})".format(
                    record.id, startinglen, len(chars)))
            print("\t{} done ({} blocks)".format(record.id, blocksprocessed))
            self.records[idx].seq = Seq("".join(chars))

    def append_dates_to_headers(self, datesfile, sep="|", drop_undated=False):
        """Append a date to each FASTA header from a CSV of 'label,date' rows,
        joined with `sep` (e.g. taxaA -> taxaA|2011). Lines that are blank, start
        with '#', or lack two comma-separated fields are skipped (so a header row
        like 'name,date' is harmlessly ignored). Call this AFTER masking, since
        masking keys off record.id.

        Tips with no matching date are kept undated by default; if drop_undated is
        True they are removed from the output instead, and each removal is reported
        to stdout.
        """
        dates = {}
        with open(datesfile, 'r') as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = [p.strip() for p in line.split(',')]
                if len(parts) < 2 or not parts[0]:
                    continue
                dates[parts[0]] = parts[1]
        total = len(self.records)
        n_dated = 0
        missing = []
        kept = []
        for record in self.records:
            if record.id in dates:
                newlabel = "{}{}{}".format(record.id, sep, dates[record.id])
                record.id = newlabel
                record.name = newlabel
                record.description = ""   # so the FASTA header is exactly newlabel
                n_dated += 1
                kept.append(record)
            else:
                missing.append(record.id)
                if drop_undated:
                    print("\tremoving (no date): {}".format(record.id))
                else:
                    kept.append(record)
        self.records = kept
        print("Appended dates to {} of {} headers (separator '{}')".format(n_dated, total, sep))
        if missing:
            if drop_undated:
                print("\tremoved {} taxa with no date".format(len(missing)))
            else:
                shown = ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
                print("\tno date found for {} taxa (kept, undated): {}".format(len(missing), shown))

    def write_full_alignment(self, outputalnprefix):
        self.outfile_full = outputalnprefix + ".recombremoved.aln"
        print("Saving full alignment with recombinant regions removed to: " + str(self.outfile_full))
        with open(self.outfile_full, 'w') as fh:
            SeqIO.write(self.records, fh, "fasta")

    def verify_masking(self, gapchar='N', report_file=None):
        """Check that masking did exactly what the recombination blocks specify:

          (1) every position inside a taxon's merged recombination block is the gap
              character in the output, and
          (2) every position OUTSIDE those blocks is unchanged from the input.

        The original (unmasked) alignment is re-read from disk (self.alnfile) as an
        independent source of truth, so call this BEFORE append_dates_to_headers,
        which rewrites record ids. Returns True iff every check passes. Prints a
        summary to stdout; if report_file is given, also writes a per-block
        inspection table ('stdout' / '-' to print it).
        """
        originals = {}
        with open(self.alnfile, 'r') as fh:
            for rec in SeqIO.parse(fh, "fasta"):
                originals[rec.id] = str(rec.seq)

        rows = []           # per-block detail for the report
        taxa_failed = []
        total_blocks = 0
        total_masked_bp = 0

        for record in self.records:
            masked = str(record.seq)
            orig = originals.get(record.id, "")
            blocks = sorted(self._blocks_for(record.id), key=lambda b: b['x1'])
            taxon_ok = True

            # (1) each block fully gap
            for b in blocks:
                x1, x2 = b['x1'], b['x2']          # 1-based inclusive
                expected_len = x2 + 1 - x1
                seg = masked[x1 - 1:x2]
                origseg = orig[x1 - 1:x2]
                fully = (len(seg) == expected_len) and (set(seg) <= set(gapchar))
                if not fully:
                    taxon_ok = False
                total_blocks += 1
                total_masked_bp += expected_len
                rows.append({'taxon': record.id, 'x1': x1, 'x2': x2,
                             'orig': origseg, 'masked': seg, 'ok': fully})

            # (2) everything outside the (sorted, non-overlapping) blocks is unchanged
            if orig:
                prev_end = 0
                for b in blocks:
                    if orig[prev_end:b['x1'] - 1] != masked[prev_end:b['x1'] - 1]:
                        taxon_ok = False
                        break
                    prev_end = b['x2']
                else:
                    if orig[prev_end:] != masked[prev_end:]:
                        taxon_ok = False

            if not taxon_ok:
                taxa_failed.append(record.id)

        all_ok = not taxa_failed
        print("Verification: {} taxa, {} recombination blocks, {} bp masked".format(
            len(self.records), total_blocks, total_masked_bp))
        if all_ok:
            print("  PASS: every recombination block fully removed; "
                  "non-recombinant sites unchanged")
        else:
            shown = ", ".join(taxa_failed[:10]) + (" ..." if len(taxa_failed) > 10 else "")
            print("  FAIL: {} taxa had problems: {}".format(len(taxa_failed), shown))

        if report_file:
            self._write_mask_report(report_file, rows, gapchar)
        return all_ok

    @staticmethod
    def _write_mask_report(report_file, rows, gapchar):
        """Write a human-readable per-block inspection table."""
        def trunc(s, n=60):
            if len(s) <= n:
                return s
            half = (n - 3) // 2
            return s[:half] + "..." + s[-half:]

        to_stdout = report_file in ("stdout", "-")
        out = sys.stdout if to_stdout else open(report_file, 'w')
        try:
            out.write("# Recombination-masking inspection report\n")
            out.write("# gap character: '{}'\n".format(gapchar))
            out.write("# Each row is one recombination block for one taxon. STATUS=removed\n")
            out.write("# means that block is now entirely '{}'. Coordinates match the\n".format(gapchar))
            out.write("# EMBL/GFF positions masked (1-based, inclusive). Long sequences are\n")
            out.write("# truncated in the middle for readability.\n")
            out.write("TAXON\tBLOCK\tLEN\tORIGINAL\tMASKED\tSTATUS\n")
            for r in rows:
                out.write("{}\t{}..{}\t{}\t{}\t{}\t{}\n".format(
                    r['taxon'], r['x1'], r['x2'], r['x2'] - r['x1'] + 1,
                    trunc(r['orig']), trunc(r['masked']),
                    "removed" if r['ok'] else "NOT-REMOVED"))
            if not rows:
                out.write("# (no recombination blocks for any output taxon)\n")
        finally:
            if not to_stdout:
                out.close()
        if not to_stdout:
            print("  wrote masking inspection report to {}".format(report_file))


# --------------------------------------------------------------------------- #
#  Gene scoring
# --------------------------------------------------------------------------- #

class RecGenic(object):
    """Score genes by how often they overlap recombination events."""

    def __init__(self, recObj, emblObj):
        self.rec = recObj
        self.genes = emblObj.genes
        self.associate_recombination_events_with_genes()

    def _overlap(self, a, b):
        return not (a['x1'] > b['x2'] or a['x2'] < b['x1'])

    def associate_recombination_events_with_genes(self):
        print("Associating recombination events with genes")
        for taxa in self.rec.regions_by_taxa_unmerged:
            for region in self.rec.regions_by_taxa_unmerged[taxa]:
                for genename, geneinfo in self.genes.items():
                    if self._overlap(geneinfo, region):
                        self.genes[genename]['rcount'] = self.genes[genename].get('rcount', 0) + 1

    def normalise_recombination_counts(self, by=None):
        if by == 'numtaxa':
            numtaxa = len(self.rec.regions_by_taxa_unmerged)
            for genename in self.genes:
                if numtaxa and 'rcount' in self.genes[genename]:
                    self.genes[genename]['rcount'] = float(self.genes[genename]['rcount']) / numtaxa
                else:
                    self.genes[genename]['rcount'] = 0

    def write_recombination_counts(self, filename, colheader="rcount"):
        with open(filename, 'w') as fh:
            fh.write("gene\t{}\n".format(colheader))
            for genename, geneinfo in self.genes.items():
                fh.write("{}\t{}\n".format(genename, geneinfo.get('rcount', 0)))


# --------------------------------------------------------------------------- #
#  Annotation parsing (-e: EMBL or GFF)
# --------------------------------------------------------------------------- #

# Gene-level feature types, preferred by -g / --genepos for a locus's coordinates.
# 'pseudogene' is a GFF type; in EMBL a pseudogene is a 'gene' feature carrying
# /pseudo.
GENE_FEATURES = ('gene', 'pseudogene')


def annotation_is_gff(path):
    """True if the first non-comment line is a 9-column, tab-separated GFF line."""
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            return len(line.rstrip('\n').split('\t')) == 9
    return False


def parse_gff_features(path):
    """GFF features as dicts with type, x1, x2 (1-based inclusive, as in EMBL),
    strand, gene and locus_tag (None if absent) and pseudo. Stops at a ##FASTA
    section. Attribute values are used as written (GFF3 %-escapes are not decoded)."""
    features, seqids = [], set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) != 9:
                continue
            attrs = {}
            for field in cols[8].split(';'):
                if '=' in field:
                    k, v = field.split('=', 1)
                    attrs[k.strip()] = v
            x1, x2 = sorted((int(cols[3]), int(cols[4])))
            seqids.add(cols[0])
            features.append({'type': cols[2], 'x1': x1, 'x2': x2,
                             'strand': '-' if cols[6] == '-' else '+',
                             'gene': attrs.get('gene'), 'locus_tag': attrs.get('locus_tag'),
                             'pseudo': cols[2] == 'pseudogene' or attrs.get('pseudo') == 'true'})
    if len(seqids) > 1:
        print("WARNING: {} has features on {} sequences; their coordinates are "
              "treated as one genome.".format(path, len(seqids)))
    return features


def label_features(features, name_key):
    """Set each feature's 'label' (None if it has neither a name nor a locus_tag):
    its name (name_key, else locus_tag), plus
      '_copyN'      when one name belongs to several loci (e.g. a 5S rRNA gene in
                    each ribosomal operon), numbered in genome order, and
      '_PSEUDOGENE' when any feature of that locus is a pseudogene.
    A locus is its locus_tag (else its coordinates), so a gene and its CDS share a
    label."""
    def name_and_locus(f):
        return f[name_key] or f['locus_tag'], f['locus_tag'] or (f['x1'], f['x2'])

    starts, pseudo = {}, set()
    for f in features:
        name, locus = name_and_locus(f)
        if name:
            starts.setdefault(name, {}).setdefault(locus, f['x1'])
            if f.get('pseudo'):
                pseudo.add(locus)
    copy = {}
    for name, loci in starts.items():
        if len(loci) > 1:
            for i, locus in enumerate(sorted(loci, key=loci.get), 1):
                copy[(name, locus)] = i
    for f in features:
        name, locus = name_and_locus(f)
        if not name:
            f['label'] = None
            continue
        label = name
        if (name, locus) in copy:
            label += "_copy{}".format(copy[(name, locus)])
        if locus in pseudo:
            label += "_PSEUDOGENE"
        f['label'] = label
    return features


def reference_columns(alnfile, refname):
    """Alignment column (1-based) of each base of sequence `refname` in the
    alignment: element p-1 is the column holding reference position p. '-' and
    '.' in the reference's row are gaps. Reads only up to the end of that row."""
    buf, found = [], False
    with open(alnfile) as fh:
        for line in fh:
            if line.startswith('>'):
                if found:
                    break
                found = line[1:].split()[:1] == [refname]
            elif found:
                buf.append(line.strip())
    if not found:
        sys.exit("ERROR: --ref: no sequence named '{}' in {}".format(refname, alnfile))
    row = "".join(buf)
    cols = [i for i, c in enumerate(row, 1) if c not in '-.']
    print("Reference '{}': {} bases over {} alignment columns ({} gap columns); "
          "converting annotation positions to alignment columns".format(
              refname, len(cols), len(row), len(row) - len(cols)))
    return cols


def remap_to_alignment(features, cols):
    """Convert features' x1/x2 from reference positions to alignment columns (in
    place), to match gubbins' block coordinates. A feature spans every column
    between its first and last base, including any gap columns inside it."""
    for f in features:
        if not (1 <= f['x1'] <= len(cols) and 1 <= f['x2'] <= len(cols)):
            sys.exit("ERROR: --ref: annotation feature {}..{} is outside the {} bp "
                     "reference; is -e the annotation of that reference?".format(
                         f['x1'], f['x2'], len(cols)))
        f['x1'], f['x2'] = cols[f['x1'] - 1], cols[f['x2'] - 1]
    return features


class EMBLparser(object):
    """Minimal annotation parser (EMBL feature table, or GFF)."""

    def __init__(self, filepath):
        self.db = []
        if annotation_is_gff(filepath):
            print("Parsing {} as a GFF file".format(filepath))
            for f in parse_gff_features(filepath):
                self.db.append({'type': f['type'], 'x1': f['x1'], 'x2': f['x2'],
                                'strand': f['strand'], 'locus_tag': f['locus_tag'] or False,
                                'gene': f['gene'] or False, 'pseudo': f['pseudo']})
        else:
            print("Parsing {} as an EMBL file".format(filepath))
            lines = open(filepath).read().splitlines()
            for block in self._generate_blocks_from_lines(lines):
                self.db.append(self._parse_block(block))
        # Label as --table does, so repeated names (e.g. 5S rRNA in each ribosomal
        # operon) stay distinct genes rather than overwriting each other.
        label_features([h for h in self.db if h['type'] in GENE_LIKE_FEATURES], 'gene')
        # Genes for -g: one entry per locus from every gene-like feature, using the
        # 'gene'/'pseudogene' feature's coordinates when the locus has one. So it
        # works with or without 'gene' features (e.g. Prokka EMBL has only CDS/RNA).
        self.genes = {}
        for h in self.db:
            if h['type'] not in GENE_LIKE_FEATURES:
                continue
            if not h.get('label'):
                print("unparsable block! {}".format(h))
            elif h['label'] not in self.genes or h['type'] in GENE_FEATURES:
                self.genes[h['label']] = h

    def _generate_blocks_from_lines(self, text):
        """A line that starts with 'FT' but not 'FT    ' begins a new block."""
        buff = []
        for line in text:
            if not line.startswith('FT'):
                continue
            if not line.startswith('FT    '):
                if buff:
                    yield buff
                buff = [line]
            else:
                buff.append(line)
        if buff:
            yield buff

    def _parse_block(self, block):
        def _x1x2parser(line):
            r = re.compile(r"(\d+)\.\.(\d+)")
            m = r.findall(line)
            if len(m) == 1:
                return (int(m[0][0]), int(m[0][1]))
            return (int(m[0][0]), int(m[-1][1]))
        h = {'type': False, 'x1': False, 'x2': False, 'strand': False,
             'locus_tag': False, 'gene': False, 'pseudo': False}
        h['type'] = block[0].strip().split()[1]
        h['strand'] = '-' if 'complement' in block[0] else '+'
        h['x1'], h['x2'] = _x1x2parser(block[0])
        for line in block:
            if '/locus_tag=' in line:
                h['locus_tag'] = line.split('"')[1]
            elif '/gene=' in line:
                h['gene'] = line.split('"')[1]
            elif '/pseudo' in line:     # /pseudo or /pseudogene=
                h['pseudo'] = True
        return h

    def write_gene_positions(self, outfile):
        """Write the same genes that -g scores (self.genes), one row per locus."""
        with open(outfile, 'w') as fh:
            fh.write("gene,x1,x2,strand\n")
            for key, value in self.genes.items():
                fh.write("{},{},{},{}\n".format(key, value['x1'], value['x2'], value['strand']))


# --------------------------------------------------------------------------- #
#  EMBL helpers for the --table feature (gene annotation of regions)
# --------------------------------------------------------------------------- #

GENE_LIKE_FEATURES = ('gene', 'pseudogene', 'CDS', 'tRNA', 'rRNA', 'tmRNA', 'ncRNA',
                      'misc_RNA')


def basic_EMBL_parsing(emblfile, feature_types=GENE_LIKE_FEATURES):
    if annotation_is_gff(emblfile):
        print("Parsing GFF file")
        return label_features(
            [{'name': f['gene'], 'x1': f['x1'], 'x2': f['x2'], 'strand': f['strand'],
              'locus_tag': f['locus_tag'], 'pseudo': f['pseudo']}
             for f in parse_gff_features(emblfile) if f['type'] in feature_types], 'name')
    print("Parsing EMBL(-like) file")
    lines = open(emblfile).read().splitlines()
    lines = [x for x in lines if x.startswith("FT")]
    geneDB = []
    for block in generate_blocks_from_lines(lines):
        # Every feature gets its own block; keep only gene-like ones (so e.g. a
        # 'source' feature isn't treated as a genome-wide gene).
        key = block[0].split()
        if len(key) < 2 or key[1] not in feature_types:
            continue
        h = {'name': None, 'x1': None, 'x2': None, 'strand': '+', 'locus_tag': None,
             'pseudo': False}
        m = re.search(r"(\d+)\.\.(\d+)", block[0])
        h['x1'] = int(m.group(1))
        h['x2'] = int(m.group(2))
        if h['x1'] > h['x2']:
            h['x1'], h['x2'] = h['x2'], h['x1']
        if 'complement' in block[0]:
            h['strand'] = '-'
        for line in block:  # block[0] won't match these anyway
            if '/gene=' in line:        # '=' so /gene_synonym= doesn't match
                h['name'] = line.split('"')[1]
            if '/locus_tag=' in line:
                h['locus_tag'] = line.split('"')[1]
            if '/pseudo' in line:       # /pseudo or /pseudogene=
                h['pseudo'] = True
        geneDB.append(h)
    return label_features(geneDB, 'name')


def generate_blocks_from_lines(text):
    """Generator: each EMBL feature key line ('FT   KEY ...', i.e. a non-space
    character in column 6) starts a new block; qualifier lines join the block."""
    buff = []
    for line in text:
        is_key = len(line) > 5 and line[5] != ' '
        if is_key and buff:
            yield buff
            buff = [line]
        else:
            buff.append(line)
    if buff:
        yield buff


def format_coverage(overlap, length):
    """Percent of a gene inside a block. '100%' only if the whole gene is inside;
    '<1%' rather than '0%' for a small non-zero overlap."""
    if overlap >= length:
        return "100%"
    pct = 100.0 * overlap / length
    if pct < 1:
        return "<1%"
    return "{}%".format(min(int(round(pct)), 99))


def draw_table_of_blocks_and_taxa_and_genes(options, rec, refcols=None):
    print("Constructing table of recombination regions")
    if options.emblfile:
        geneDB = basic_EMBL_parsing(options.emblfile)
        if refcols is not None:
            remap_to_alignment(geneDB, refcols)
        rec.append_genes_into_regions(geneDB, key_name='label')
    if options.tablefile != "stdout":
        fh = open(options.tablefile, 'w')
    else:
        fh = sys.stdout
    fh.write("REGION\tCO-ORDS\tLENGTH\tN_GENOMES\tTAXA\tSNPs\tGENES\tGENE_COVERAGE\n")
    # Rows in genome order (start, then end); blocks with identical coordinates keep
    # their EMBL order. REGION numbers follow this order.
    for idx, region in enumerate(sorted(rec.regions, key=lambda r: (r['x1'], r['x2']))):
        genes = region.get('genes', ["N/A"])
        if 'gene_coverage' in region:
            coverage = ",".join("{}({})".format(g, format_coverage(*region['gene_coverage'][g]))
                                for g in genes)
        else:
            coverage = "N/A"
        fh.write("{}\t{}..{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
            idx + 1, region['x1'], region['x2'], region['x2'] - region['x1'] + 1,
            len(region['taxa']), ",".join(region['taxa']),
            region['SNPs'], ",".join(genes), coverage))  # already unique, in genomic order
    if fh is not sys.stdout:
        fh.close()


# --------------------------------------------------------------------------- #
#  CLI
# --------------------------------------------------------------------------- #

def get_user_options():
    parser = argparse.ArgumentParser(description="making sense of gubbins' rec file")
    # Show a 'required arguments' section above the default optional one (argparse
    # lists added groups after it, so pop the optional group and re-append it).
    optional = parser._action_groups.pop()
    required = parser.add_argument_group('required arguments')
    required.add_argument('-r', required=True, action='store', dest="tabfile",
                          help="Gubbins recombination predictions (*.recombination_predictions.embl)",
                          default="", metavar="RECOMB_EMBL")
    parser._action_groups.append(optional)
    parser.add_argument("--version", action="version", version="%(prog)s " + __version__,
                        help="show the version and exit")
    inputs = parser.add_argument_group('inputs')
    inputs.add_argument("-e", action="store", dest="emblfile",
                        help="Reference genome annotation in EMBL or GFF format (not a Gubbins output)",
                        default="", metavar="ANNOTATION")
    inputs.add_argument("-a", "--aln", action="store", dest="beastalnin",
                        help="Input multi-FASTA alignment (needed by --ref and -b)",
                        default="", metavar="ALIGNMENT")
    inputs.add_argument("--ref", action="store", dest="refname",
                        help="Reference sequence name in -a; needed if the alignment has gaps not "
                             "present in the reference. Converts -e gene positions to match the "
                             "multiple sequence alignment",
                        default="", metavar="NAME")

    taxa = parser.add_argument_group('taxa selection')
    taxa.add_argument("--taxa", action="store", dest="taxafile",
                      help="Analyse only these taxa (one taxa per line)", default="", metavar="FILE")
    taxa.add_argument("--invert", action="store_true", dest="inverttaxafile",
                      help="exclude the taxa (--taxa) rather than include", default=False)

    outputs = parser.add_argument_group(
        'block and gene outputs',
        "Gene results need -e. If the alignment has gaps not present in the reference, "
        "also give -a and --ref.")
    outputs.add_argument("--table", action="store", dest="tablefile",
                         help="Table of recombination blocks, with the genes each hits if -e "
                              "('stdout' to print)",
                         default="", metavar="FILE")
    outputs.add_argument("-g", action="store", dest="genes",
                         help="Per-gene score: genomes in overlapping blocks / genomes with recombination",
                         default="", metavar="FILE")
    outputs.add_argument("--genepos", action="store", dest="genepos",
                         help="Gene positions from -e (gene,x1,x2,strand; alignment columns with --ref)",
                         default="", metavar="FILE")

    stats = parser.add_argument_group('statistics')
    stats.add_argument("--blocksize", action="store_true", dest="blocksize",
                       help="report length of recombination fragments", default=False)

    hotspot = parser.add_argument_group(
        'create hotspot / missing-data tables for iCANDY',
        "Positions are alignment columns (not changed by --ref); -l is the alignment length.")
    hotspot.add_argument("--hotspot", action="store", dest="hotspotfile",
                         help="Per-position count of recombination blocks, for iCANDY (needs -l)",
                         default="", metavar="FILE")
    hotspot.add_argument("--missingplot", action="store", dest="missingdataplotfile",
                         help="outfile for missing data file (needs genome length and num taxa)",
                         default="", metavar="FILE")
    hotspot.add_argument("--inversemissing", action="store_true", dest="inversemissing",
                         help="missing data inversed, i.e. shows proportion of data", default=False)
    hotspot.add_argument("-l", action="store", dest="genome_length",
                         help="Alignment length in columns (needed by --hotspot and --missingplot)",
                         default="", metavar="INT")
    hotspot.add_argument("-n", action="store", dest="num_taxa",
                         help="number of taxa", default="", metavar="INT")

    beast = parser.add_argument_group(
        'mask recombination in -a (e.g. for BEAST)',
        "Masking runs only when -b is given; the options below apply only with -b.")
    beast.add_argument("-b", action="store", dest="beastprefix", nargs="?", const="",
                       help="Run masking of -a; writes PREFIX.recombremoved.aln (PREFIX optional, "
                            "default: -a name without extension)",
                       default=None, metavar="PREFIX")
    beast.add_argument("--gapchar", action="store", dest="gapchar",
                       help="gap character for removed recombination blocks [default: 'N']",
                       default="N", metavar="CHAR")
    beast.add_argument("--maskall", action="store_true", dest="maskall",
                       help="mask the union of ALL reported recombination regions in every "
                            "tip, not just the regions reported for each tip (default: per-tip)",
                       default=False)
    beast.add_argument("-d", "--dates", action="store", dest="dates",
                       help="CSV of 'label,date(year)'; appends the date to each matching "
                            "FASTA header in the masked alignment", default="", metavar="FILE")
    beast.add_argument("--datesep", action="store", dest="datesep",
                       help="separator between label and date in headers [default: '|']",
                       default="|", metavar="STR")
    beast.add_argument("--dropundated", action="store_true", dest="dropundated",
                       help="with -d, remove tips that have no date in the CSV "
                            "(default: keep them, undated)", default=False)
    beast.add_argument("--verify", action="store_true", dest="verify",
                       help="after masking, check that every recombination block became "
                            "gap chars and non-recombinant sites are unchanged; print a summary",
                       default=False)
    beast.add_argument("--maskreport", action="store", dest="maskreport",
                       help="write a per-taxon, per-block masking inspection table to FILE "
                            "('stdout' to print); implies --verify", default="", metavar="FILE")

    return parser.parse_args()


def main():
    options = get_user_options()
    rec = Rec(options.tabfile.split(',')[0])

    if options.taxafile:
        rec.subset_taxa(options.taxafile, options.inverttaxafile)
        print("Subsetting on {}: {} recombination regions across {} taxa (with recombinations)".format(
            options.taxafile, len(rec.regions), len(rec.regions_by_taxa_unmerged)))

    # --ref: annotation positions are on the reference; gubbins blocks are alignment
    # columns. Map between them using the reference's (gapped) row in -a.
    refcols = None
    if options.refname:
        if not options.beastalnin:
            sys.exit("ERROR: --ref needs the alignment containing the reference (-a).")
        if not options.emblfile:
            print("WARNING: --ref has no effect without -e: it only converts the annotation's "
                  "gene positions to alignment columns.")
        else:
            refcols = reference_columns(options.beastalnin, options.refname)

    embl = None
    if options.emblfile:
        embl = EMBLparser(options.emblfile)
        if refcols is not None:
            remap_to_alignment(embl.db, refcols)

    # ---- tables ----
    if options.tablefile:
        draw_table_of_blocks_and_taxa_and_genes(options, rec, refcols)
    if options.hotspotfile:
        rec.hotspot_plot(options.hotspotfile, options.genome_length)
    if options.missingdataplotfile:
        rec.missing_data_plot(options.missingdataplotfile, options.genome_length,
                              options.num_taxa, options.inversemissing)

    # ---- statistics ----
    if options.blocksize:
        rec.report_block_stats(rec.regions)

    # ---- recombination-masked alignment ----
    if options.beastprefix is not None and options.beastalnin:
        prefix = options.beastprefix or os.path.splitext(options.beastalnin)[0]
        beast = RecAln(rec, options.beastalnin)
        beast.set_alignment_for_BEAST(options.gapchar, options.maskall)
        # Verify BEFORE dating, while record ids still match the input alignment.
        if options.verify or options.maskreport:
            ok = beast.verify_masking(gapchar=options.gapchar,
                                      report_file=(options.maskreport or None))
            if not ok:
                print("WARNING: masking verification FAILED (see above)")
        if options.dates:
            beast.append_dates_to_headers(options.dates, options.datesep, options.dropundated)
        beast.write_full_alignment(prefix)
    else:
        if options.beastprefix is not None:
            print("WARNING: -b has no effect without -a: it masks the alignment given by -a.")
        elif options.beastalnin:
            print("NOTE: -a given without -b, so no masked alignment is written.")
        # Masking options do nothing without -b: say so rather than ignore them silently.
        unused = [flag for flag, given in (
            ("--gapchar", options.gapchar != "N"), ("--maskall", options.maskall),
            ("-d/--dates", bool(options.dates)), ("--datesep", options.datesep != "|"),
            ("--dropundated", options.dropundated), ("--verify", options.verify),
            ("--maskreport", bool(options.maskreport))) if given]
        if unused:
            print("WARNING: {} {} no effect without -b (masking).".format(
                ", ".join(unused), "has" if len(unused) == 1 else "have"))

    # ---- per-gene recombination scoring ----
    if options.genes:
        if embl is None:
            sys.exit("ERROR: -g (gene scoring) requires an annotation (-e).")
        recgene = RecGenic(rec, embl)
        recgene.normalise_recombination_counts(by='numtaxa')
        recgene.write_recombination_counts(options.genes)
    if options.genepos:
        if embl is None:
            sys.exit("ERROR: --genepos requires an annotation (-e).")
        embl.write_gene_positions(options.genepos)


if __name__ == "__main__":
    main()
