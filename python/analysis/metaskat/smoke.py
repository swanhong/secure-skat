"""Prepared-only split test and synthetic boundaries; no source PGEN fixtures."""
import csv
import json
from pathlib import Path
import time
import numpy as np
from .adapter import load
from python_skat.load_preprocessed import read_dosages
from .pipeline import export, combine, write_json
from .runtime import HERE, run_r
from preprocessing.model import GeneRef, VariantRef, GeneVariants, GeneBlock, PhenoCovRows
from preprocessing.output import write_outputs, write_cohort_counts
from preprocessing.site import write_public_var_list


def fixture(root, y, cov, blocks, keys, seed=20261124):
    sites = []
    splits = np.array_split(np.random.default_rng(seed).permutation(len(y)), 2)
    assert not set(splits[0]) & set(splits[1])
    for study, indices in enumerate(splits):
        site = root/f'site{study}'; directory = site/'prepared/local/ALL/chr21'
        groups = [GeneVariants(GeneRef(f'g{i}',f'g{i}','21',i),
                  tuple(VariantRef(k,int(k.split(':')[1]),'PASS') for k in variants)) for i,variants in enumerate(keys)]
        local_blocks = tuple(GeneBlock(g.gene,g.variants,(),z[indices],np.empty((0,0)),np.empty((0,0)))
                             for g,z in zip(groups,blocks))
        rows = PhenoCovRows(tuple(map(str,indices)),cov[indices],y[indices])
        write_outputs(directory,local_blocks,rows,PhenoCovRows((),(),()),party=1)
        counts = {v.key:int(np.where(z[indices,j]==9,0,z[indices,j]).sum())
                  for g,z in zip(groups,blocks) for j,v in enumerate(g.variants)}
        write_cohort_counts(directory,local_blocks,1,counts,len(indices))
        write_public_var_list(directory/'public_variants.tsv',groups)
        (directory/'max_maf.txt').write_text('0.01\n')
        config = site/'config'; config.mkdir()
        values = dict(run_dir=str(site), ancestries=['ALL'], chromosomes=[21], global_max_maf=[.01,.001],
                      phenotype_columns=[f'p{i}' for i in range(y.shape[1])], covariate_columns=[f'x{i}' for i in range(cov.shape[1])])
        (config/'configGlobal.toml').write_text('\n'.join(f'{k} = {json.dumps(v)}' for k,v in values.items()))
        for name in ('configLocal.toml','configPrepare.toml'):
            (config/name).touch()
        sites.append((directory, config, site/'export'))
    write_json(root/'split.json', dict(seed=seed, n_sites=list(map(len,splits)), disjoint=True))
    return sites


def oracle(sites, root):
    errors = []
    for unit in sorted((sites[0][2]/'units').iterdir()):
        other = sites[1][2]/'units'/unit.name
        manifests = [json.loads((p/'manifest.json').read_text()) for p in (unit,other)]
        if any(m['status']=='empty_unit' for m in manifests):
            continue
        work = root/unit.name; work.mkdir(parents=True)
        tables = []
        for p in (unit,other):
            with (p/'summary.MInfo').open() as stream:
                tables.append(list(csv.DictReader((s for s in stream if not s.startswith('#')), delimiter=' ')))
        for gene in dict.fromkeys(r['SetID'] for t in tables for r in t):
            records = [r for t in tables for r in t if r['SetID']==gene]
            ids = list(dict.fromkeys(r['SNPID'] for r in records))
            major = {r['SNPID']:r['MajorAllele'] for r in reversed(records)}
            zs = []
            for (directory,_,_), table in zip(sites,tables):
                data, groups, _ = load(directory,[.01])
                gi = data.genes.index(gene); z = np.zeros((data.sample_count_a,len(ids)))
                block = read_dosages(directory/f'A/geno/block.{gi}.bin', data.sample_count_a,
                                     data.public_variant_counts[gi], dtype=np.int8)
                available = {r['SNPID'] for r in table if r['SetID']==gene}
                for j,v in enumerate(groups[gi].variants):
                    if v.key in available:
                        col = block[:,j].astype(float); col[col==9] = np.nan
                        z[:,ids.index(v.key)] = col if v.key.split(':',3)[2]==major[v.key] else 2-col
                zs.append(z)
            np.savetxt(work/f'{gene}.txt',np.vstack(zs),fmt='%.17g')
        run_r('oracle',[HERE/'oracle.R',unit/'summary',other/'summary',sites[0][0],sites[1][0],manifests[0]['spec']['phenotype_index'],work],work/'run.log')
        with (work/'comparison.csv').open() as stream:
            errors.extend(list(csv.DictReader(stream)))
    return dict(comparisons=len(errors),max_p_abs_error=max(float(r['p_abs_error']) for r in errors))


def smoke(out, prepared=None):
    out = out.resolve(); out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError('smoke --out must be empty')
    started = time.monotonic(); rng = np.random.default_rng(20261124)
    cov = rng.normal(size=(1200,2)); cov = np.column_stack((cov,np.ones(1200),cov[:,0]*2))
    blocks = [np.zeros((1200,k),dtype=np.int8) for k in (3,1,0,3,2,1)]
    keys = [['chr21:100:A:C','chr21:200:A:G','chr21:300:'+('A'*100)+':A'],
            ['chr21:400:A:C'],[],[],['chr21:500:A:C','chr21:600:A:C'],['chr21:700:A:C']]
    parts = np.array_split(np.random.default_rng(20261124).permutation(1200),2)
    for rows in parts:
        for j,count in enumerate((1,3,5)):
            blocks[0][rows[:count],j] = 1
        blocks[4][rows[:2],:] = 1
        blocks[4][rows[10:100],0] = 9  # exactly 15%, excluded
        blocks[4][rows[10:15],1] = 9  # retained and imputed by R
    blocks[0][parts[1],0] = 2-blocks[0][parts[1],0]  # major allele reversal
    blocks[5][parts[0][:3],0] = 1  # only one study contributes
    blocks[3] = blocks[0].copy(); keys[3] = keys[0].copy()  # BIM dedup
    cases = [('edges', np.column_stack((rng.normal(size=1200),rng.normal(size=1200))),cov,blocks,keys)]
    candidate = prepared or HERE.parents[2]/'output/test1112/1kg-A/prepared/local/ALL/chr21'
    if candidate.is_dir():
        data, groups, _ = load(candidate,[.01])
        blocks = [read_dosages(candidate/f'A/geno/block.{i}.bin', data.sample_count_a,
                              data.public_variant_counts[i], dtype=np.int8)[:, :24]
                  for i in range(min(3,len(groups)))]
        cases.append(('real_split',data.phenotypes,data.covariates,blocks,[[v.key for v in g.variants[:24]] for g in groups[:3]]))
    results = []
    for name,y,cov,blocks,keys in cases:
        root = out/name; root.mkdir(); sites = fixture(root,y,cov,blocks,keys)
        for i,(_,config,destination) in enumerate(sites):
            export(config,destination,f'site{i}')
        inputs = [s[2]/'units' for s in sites]
        hidden = [(directory,directory.with_name('hidden')) for directory,_,_ in sites]
        try:
            for directory,dest in hidden: directory.rename(dest)
            for model in ('Hom','Het'): combine(inputs,root/model,model)
        finally:
            for directory,dest in hidden: dest.rename(directory)
        results.append(dict(case=name,**oracle(sites,root/'oracle')))
        unit = next(inputs[0].iterdir()); stamp = (unit/'manifest.json').stat().st_mtime_ns
        export(sites[0][1],sites[0][2],'site0')
        assert (unit/'manifest.json').stat().st_mtime_ns == stamp
        export(sites[0][1],root/'estimate','site0',dry_run=True)
        assert not (root/'estimate').exists()
        # Same-sized metadata changes must not silently reuse a different analysis.
        try:
            export(sites[0][1],sites[0][2],'site0',max_genes=1)
        except ValueError as error:
            assert 'resume options changed' in str(error)
        else:
            raise AssertionError('changed pilot options were reused')
        if name == 'edges':
            m = json.loads((inputs[0]/'ALL.chr21.p0.maf0.01/manifest.json').read_text())
            assert m['genes'][4]['qc_missing']==1 and m['genes'][4]['variants']==1
            assert m['genes'][1]['qc_monomorphic']==1 and m['genes'][2]['variants']==0
            assert ('A'*100) in (inputs[0]/'ALL.chr21.p0.maf0.01/summary.MInfo').read_text()
            # An abandoned staging directory is not a completed unit.
            (sites[0][2]/'private/abandoned').mkdir()
            missing = inputs[0]/'ALL.chr21.p0.maf0.01'
            missing.rename(sites[0][2]/'private/previous-unit')
            export(sites[0][1],sites[0][2],'site0')
            assert (missing/'summary.MSSD').is_file()
    # Entirely empty units remain explicit failures, never a one-study analysis.
    empty = fixture(out/'empty',y,cov,[np.zeros((len(y),1),dtype=np.int8)],[['chr21:800:A:C']])
    for i,(_,config,destination) in enumerate(empty): export(config,destination,f'empty{i}')
    try:
        combine([s[2]/'units' for s in empty],out/'empty-combine')
    except ValueError:
        with (out/'empty-combine/meta_results.csv').open() as f:
            assert all(r['status']=='not_computed_empty_site' and r['r_skat_davies_p']=='NA' for r in csv.DictReader(f))
    else:
        raise AssertionError('empty units must fail explicitly')
    write_json(out/'report.json',dict(results=results,seconds=time.monotonic()-started))
    print(out/'report.json')
