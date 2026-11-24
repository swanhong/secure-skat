"""Trusted prepared-local inputs -> one BED and cutoff-specific SetID files."""
from contextlib import ExitStack
from pathlib import Path
import sys
import numpy as np
from python_skat.load_preprocessed import PlainInput, read_plain_input, global_maf_keep

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from preprocessing.site import read_public_var_list


def load(directory, cutoffs, metadata_only=False):
    if metadata_only:
        data = PlainInput(directory, directory, (directory/'genes.txt').read_text().splitlines(),
                          list(map(int, (directory/'block_sizes.txt').read_text().split())),
                          0, 0, np.empty((0, 0)), np.empty((0, 0)), local=True)
    else:
        data = read_plain_input(directory, local=True)
        if data.phenotypes.shape[0] != data.sample_count_a or not all(
                np.isfinite(x).all() for x in (data.phenotypes, data.covariates)):
            raise ValueError('phenotype/covariate row count or finite-value mismatch')
    groups = read_public_var_list(directory/'public_variants.tsv')
    if data.genes != [g.gene.gene_id for g in groups] or data.public_variant_counts != [len(g.variants) for g in groups]:
        raise ValueError('gene/variant mapping order or dimensions mismatch')
    if any(not 0 < c <= float((directory/'max_maf.txt').read_text()) for c in cutoffs):
        raise ValueError('invalid cutoff or cutoff exceeds prepared maximum')
    masks = {c: global_maf_keep(data, c).keep_public for c in cutoffs}
    return data, groups, masks


def bed_column(genotype):
    # MetaSKAT counts BIM a2: 00=0, 10=1, 11=2, 01=missing.
    codes = np.choose(np.where(genotype == 9, 3, genotype), [0, 2, 3, 1]).astype(np.uint8)
    codes = np.pad(codes, (0, (-len(codes)) % 4)).reshape(-1, 4)
    return np.bitwise_or.reduce(codes << np.array([0, 2, 4, 6], dtype=np.uint8), axis=1).tobytes()


def convert(data, groups, masks, work, max_genes=None):
    records = {c: [] for c in masks}
    seen = set()
    with ExitStack() as stack:
        bed = stack.enter_context((work/'input.bed').open('wb'))
        bim = stack.enter_context((work/'input.bim').open('w'))
        sets = {c: stack.enter_context((work/f'{c}.set').open('w')) for c in masks}
        bed.write(bytes([0x6c, 0x1b, 0x01]))
        for i, group in enumerate(groups[:max_genes]):
            size = data.public_variant_counts[i]
            path = data.directory_a/f'A/geno/block.{i}.bin'
            if path.stat().st_size != data.sample_count_a * size:
                raise ValueError(f'genotype block size mismatch: {path}')
            z = np.fromfile(path, dtype=np.int8).reshape(data.sample_count_a, size)
            if not np.isin(z, [0, 1, 2, 9]).all():
                raise ValueError('genotype must contain 0, 1, 2 or 9')
            missing = (z == 9).mean(axis=0)
            variable = np.where(z == 9, -1, z).max(axis=0) > np.where(z == 9, 3, z).min(axis=0)
            qc = (missing < .15) & variable
            for cutoff, keep in masks.items():
                selected = np.flatnonzero(keep[i] & qc)
                if len(selected) > 20000:
                    raise ValueError(f'{group.gene.gene_id}, cutoff={cutoff}: {len(selected)} variants after QC exceeds MetaSKAT limit of 20000')
                records[cutoff].append(dict(gene_id=group.gene.gene_id, gene_index=i,
                    input_variants=size, maf_pass=int(keep[i].sum()), variants=len(selected),
                    qc_missing=int((keep[i] & (missing >= .15)).sum()),
                    qc_monomorphic=int((keep[i] & (missing < .15) & ~variable).sum())))
                for j in selected:
                    key = group.variants[j].key
                    if key not in seen:
                        chrom, pos, ref, alt = key.split(':', 3)
                        bed.write(bed_column(z[:, j]))
                        bim.write(f'{chrom} {key} 0 {pos} {ref} {alt}\n')
                        seen.add(key)
                    sets[cutoff].write(f'{group.gene.gene_id} {key}\n')
    return records
