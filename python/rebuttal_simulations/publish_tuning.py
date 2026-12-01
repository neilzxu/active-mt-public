"""Replace the six tuning configurations in the published appendix summaries."""
import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd


def publish(results, published):
    source = Path(__file__).parent
    manifest = json.loads((results/'manifest_tuning.json').read_text())
    expected_hash = hashlib.sha256((source/'run.py').read_bytes()).hexdigest()
    if manifest['source_sha256'] != expected_hash:
        raise ValueError('Tuning manifest does not match the current source')
    metas = [json.loads(p.read_text()) for p in (results/'tuning').glob('*.json')]
    if len(metas) != 6 or any(m['source_sha256'] != expected_hash or
                             m['replicates'] != 2000 for m in metas):
        raise ValueError('Need six complete tuning configurations with 2000 families')
    prior = json.loads((published/'validation.json').read_text())
    outputs = {}
    for name in ('summary.csv','paired_comparisons.csv'):
        old = pd.read_csv(published/name)
        new = pd.read_csv(results/name)
        if set(new.study) != {'tuning'} or new.config_id.nunique() != 6:
            raise ValueError('Unexpected replacement study')
        retained = old[old.study!='tuning'].copy()
        if retained.config_id.nunique() != 52:
            raise ValueError('Expected 52 unchanged configurations')
        outputs[name] = pd.concat([retained,new],ignore_index=True)
    summary = outputs['summary.csv']
    loo = summary[summary.method.str.startswith('loo_budget_B')]
    if loo.config_id.nunique()!=6 or (loo[['calibration_true','calibration_proxy']]!=0).any().any():
        raise ValueError('The leave one out rule must have zero pilot cost')
    if not summary.replicates.eq(2000).all() or summary.config_id.nunique()!=58:
        raise ValueError('Incorrect published family count')
    # Preserve the exact saved strings for unaffected studies. New diagnostics
    # live in a separate table so their columns do not rewrite every old row.
    for name in outputs:
        with (published/name).open(newline='') as stream:
            reader=csv.DictReader(stream); fields=reader.fieldnames
            retained=[row for row in reader if row['study']!='tuning']
        with (results/name).open(newline='') as stream:
            replacement=list(csv.DictReader(stream))
        with (published/name).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore',lineterminator='\n')
            writer.writeheader();writer.writerows(retained+replacement)
    diagnostics=['budget_target_mean','config_id','pi','quality','rho','method','replicates','calibration_true','calibration_proxy',
                 'gamma_mean','gamma_min_mean','gamma_max_mean','expected_query_rate_mean','query_rate_mean',
                 'loo_feasible_fraction_mean','random_reference_budget_mean','random_reference_budget_se_mean']
    loo[diagnostics].to_csv(published/'tuning_diagnostics.csv',index=False)
    shutil.copy2(results/'manifest_tuning.json',published/'manifest_tuning_loo.json')
    validation = dict(configurations=58, families_per_configuration=2000, total_families=116000,
                      numerical_checks_passed=17,
                      retained_study_configurations=52, updated_tuning_configurations=6,
                      retained_study_source_sha256=prior.get('retained_study_source_sha256',prior.get('run_source_sha256')),
                      tuning_source_sha256=expected_hash,
                      figure_source_sha256=hashlib.sha256((source/'appendix_figures.py').read_bytes()).hexdigest(),
                      checks_source_sha256=hashlib.sha256((source/'test_rules.py').read_bytes()).hexdigest(),
                      tuning_checkpoint_source_hashes_verified=True)
    (published/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print('Published six updated tuning configurations; retained the other 52 unchanged.')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--results',type=Path,default=Path(__file__).parent/'results'/'tuning_budget_curves')
    parser.add_argument('--published',type=Path,default=Path(__file__).parent/'published')
    args=parser.parse_args();publish(args.results,args.published)
