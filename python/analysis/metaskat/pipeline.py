"""Atomic local export and directory-only summary combination."""
import csv
import json
from pathlib import Path
import tempfile
import time
from config import load_party_config
from .adapter import load, convert
from .runtime import run_r, VERSIONS

POLICY = 'local ALL-count MAF; ancestry missing<0.15 and variance>0; stored missing 9 mean-imputed, legacy zeros retained; unchanged phenotypes; site null; Beta(1,25)'


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def export(config, out, site, ancestries=None, chromosomes=None, phenotypes=None, cutoffs=None, max_genes=None, dry_run=False):
    c = load_party_config(config)
    selections = [ancestries, chromosomes, phenotypes, cutoffs]
    fields = ['ancestries', 'chromosomes', 'phenotype_columns', 'global_max_maf']
    for i, field in enumerate(fields):
        selections[i] = selections[i] or c[field]
        if len(set(selections[i])) != len(selections[i]) or not set(selections[i]) <= set(c[field]):
            raise ValueError(f'invalid selection: {field}')
    ancestries, chromosomes, phenotypes, cutoffs = selections
    if max_genes is not None and max_genes < 1:
        raise ValueError('--max-genes must be positive')
    for anc in ancestries:
        for chrom in chromosomes:
            directory = (Path(c['run_dir'])/'prepared/local'/anc/f'chr{chrom}').resolve()
            if out.resolve() == directory or directory in out.resolve().parents:
                raise ValueError('--out must be outside prepared inputs')
            data, groups, masks = load(directory, cutoffs, dry_run)
            if dry_run:
                for cutoff, keep in masks.items():
                    counts = [int(x.sum()) for x in keep[:max_genes]]
                    print(json.dumps(dict(ancestry=anc, chromosome=chrom, cutoff=cutoff,
                        MSSD_upper_bytes_per_phenotype=1+sum(2*m*(m+1)+4 for m in counts),
                        phenotypes=len(phenotypes))))
                continue
            if data.phenotypes.shape[1] != len(c['phenotype_columns']) or data.covariates.shape[1] != len(c['covariate_columns']) or data.sample_count_a == 0:
                raise ValueError('configured phenotype/covariate dimensions mismatch')
            if (directory/'config.json').exists():
                prepared = json.loads((directory/'config.json').read_text())
                for key in ('phenotype_columns', 'covariate_columns'):
                    if key in prepared and prepared[key] != c[key]:
                        raise ValueError(f'prepared/config {key} order mismatch')
            pending = []
            for cutoff in cutoffs:
                for phenotype in phenotypes:
                    pi = c['phenotype_columns'].index(phenotype)
                    spec = dict(prepared=str(directory), site=site, ancestry=anc, chromosome=chrom,
                        phenotype_name=phenotype, phenotype_index=pi, phenotype_columns=c['phenotype_columns'],
                        covariate_columns=c['covariate_columns'], cutoff=cutoff, max_genes=max_genes, packages=VERSIONS, policy=POLICY)
                    target = out/'units'/f'{anc}.chr{chrom}.p{pi}.maf{cutoff}'
                    if target.exists():
                        manifest = json.loads((target/'manifest.json').read_text())
                        if manifest['spec'] != spec:
                            raise ValueError('resume options changed; use a new --out')
                        if manifest['status']=='ok' and any(not (target/f'summary.{ext}').is_file() for ext in ('MSSD','MInfo')):
                            raise ValueError(f'incomplete unit: {target}')
                        print('Reusing', target)
                    else:
                        pending.append((cutoff, pi, spec, target))
            if not pending:
                continue
            private = out/'private'; private.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=private) as tmp:
                work = Path(tmp)
                records = convert(data, groups, {k:masks[k] for k in dict.fromkeys(p[0] for p in pending)}, work, max_genes)
                for cutoff, pi, spec, target in pending:
                    staging = Path(tempfile.mkdtemp(prefix='unit-', dir=private))
                    status = 'ok' if any(g['variants'] for g in records[cutoff]) else 'empty_unit'
                    started = time.monotonic()
                    if status == 'ok':
                        run_r('export', [directory, work, cutoff, pi, staging/'summary'], staging/'run.log')
                    write_json(staging/'manifest.json', dict(spec=spec, status=status, n=data.sample_count_a,
                        ALL_cohort_n=int((directory/'A/cohort_size.txt').read_text()), genes=records[cutoff], seconds=time.monotonic()-started))
                    target.parent.mkdir(parents=True, exist_ok=True)
                    staging.rename(target)
    return out/'units'


def combine(inputs, out, model='Hom'):
    catalogs = []
    for directory in inputs:
        entries = [json.loads(p.read_text()) | {'path':p.parent} for p in directory.glob('*/manifest.json')]
        catalog = {tuple(m['spec'][k] for k in ('ancestry','chromosome','phenotype_name','cutoff')):m for m in entries}
        if not catalog or len(catalog) != len(entries):
            raise ValueError('missing or duplicate summary units')
        catalogs.append(catalog)
    if catalogs[0].keys() != catalogs[1].keys():
        raise ValueError('summary analysis coverage differs')
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError('combine --out must be empty')
    rows = []
    for index, key in enumerate(sorted(catalogs[0])):
        a, b = [c[key] for c in catalogs]
        if a['spec']['site']==b['spec']['site'] or any(m['spec']['packages']!=VERSIONS or m['spec']['policy']!=POLICY for m in (a,b)):
            raise ValueError('site labels or analysis policy/version mismatch')
        if a['spec']['phenotype_columns'] != b['spec']['phenotype_columns'] or a['spec']['max_genes'] != b['spec']['max_genes']:
            raise ValueError('phenotype order or pilot/full selection differs')
        genes = list(dict.fromkeys(g['gene_id'] for m in (a,b) for g in m['genes']))
        empty = any(m['status']=='empty_unit' for m in (a,b))
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            gene_file = Path(tmp)/'genes.txt'; gene_file.write_text('\n'.join(genes)+'\n')
            result = Path(tmp)/'results.csv'
            if empty:
                values = [dict(gene_id=g, r_burden_p='NA', r_skat_davies_p='NA', r_skat_davies_converged='NA', status='not_computed_empty_site', error='empty unit') for g in genes]
            else:
                run_r('combine', [a['path']/'summary', b['path']/'summary', gene_file, result, model], out/f'{index}.log')
                with result.open() as stream:
                    values = list(csv.DictReader(stream))
            for gi, row in enumerate(values):
                rows.append(dict(chromosome=key[1], gene_index=gi, phenotype_index=a['spec']['phenotype_index'],
                    phenotype_name=key[2], ancestry=key[0], cutoff=key[3], model=model, r_skat_liu_p='NA', n_site1=a['n'], n_site2=b['n'], **row))
    with (out/'meta_results.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    failures = [r for r in rows if r['status'] in ('error','not_computed_empty_site')]
    write_json(out/'manifest.json', dict(inputs=list(map(str,inputs)), model=model, packages=VERSIONS, policy=POLICY, failures=failures))
    if failures:
        raise ValueError('some units/genes were not computed; see meta_results.csv and manifest.json')
    return out/'meta_results.csv'
