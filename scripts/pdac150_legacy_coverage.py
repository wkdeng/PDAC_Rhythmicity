"""Checksum-verified legacy coverage illustrations, isolated from PDAC-150 inference."""
from __future__ import annotations
import hashlib, json
from pathlib import Path

def _sha(path: Path) -> str: return hashlib.sha256(path.read_bytes()).hexdigest()

def _excluded(root: Path, samples):
    import csv
    with (root/'config/tcga_pdac_150.tsv').open() as handle:
        allowed={r['sample_id'] for r in csv.DictReader(handle,delimiter='\t')}
    return [str(sample) not in allowed for sample in samples]

def _bundle(root: Path, figure: str, manifest_name: str, tables: dict[str,str]):
    import pandas as pd
    base=root/'data/ref/legacy_coverage'/figure; manifest_path=base/manifest_name
    if not manifest_path.is_file(): raise FileNotFoundError(f'Missing authorized legacy coverage manifest: {manifest_path}')
    meta=json.loads(manifest_path.read_text()); hashes=meta.get('table_sha256',meta.get('source_sha256',{})); loaded={}
    for key,filename in tables.items():
        path=base/filename; expected=hashes.get(filename)
        if not path.is_file() or not expected: raise ValueError(f'{figure}: missing checksum for {filename}')
        if _sha(path)!=expected: raise ValueError(f'{figure}: checksum mismatch for {filename}')
        loaded[key]=pd.read_csv(path,sep='\t')
    samples=loaded.get('samples',loaded.get('manifest'))
    if samples is not None and 'sample_id' in samples: samples['excluded_from_primary_cohort']=_excluded(root,samples.sample_id)
    loaded['provenance']={**meta,'legacy_illustration_only':True,'note':'Original phases/PSI/PDUI and specimen IDs retained; excluded from PDAC-150 primary cohort statistics.'}
    return loaded

def load_fig03(root: str|Path):
    return _bundle(Path(root),'fig03','Figure3E_SLK_bam_provenance.json',
                   {key:f'Figure3E_SLK_bam_{key}.tsv' for key in ('coverage','junctions','qc','exons','samples')})

def load_fig04(root: str|Path):
    return _bundle(Path(root),'fig04','S10D_TMEM183A_source_provenance.json',
                   {'manifest':'S10D_TMEM183A_coverage_manifest.tsv',
                    'coverage':'S10D_TMEM183A_per_base_coverage.tsv',
                    'model':'S10D_TMEM183A_gene_model.tsv'})
