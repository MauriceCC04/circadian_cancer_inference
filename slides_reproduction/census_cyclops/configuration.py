"""Create an explicit feature-availability sensitivity before any fitting."""
import argparse
from copy import deepcopy
from pathlib import Path

from .cohort import load_frozen
from .pipeline import DEFAULT_CONFIG, configuration_hash, load_config, write_json


def availability_configuration(frozen, output, base=DEFAULT_CONFIG):
    obs, X, genes, provenance = load_frozen(frozen)
    export = provenance['export']
    if export['missing_measurement_policy'] != 'drop-features':
        raise ValueError('This sensitivity requires an explicitly exported common-feature intersection.')
    cfg=deepcopy(load_config(base))
    declared=set(cfg['core_panel']+cfg['core_text_sensitivity_panel']+cfg['expanded_panel']+cfg['window_genes'])
    missing=sorted(declared-set(genes))
    if not set(missing).issubset(export['dropped_genes']):
        raise ValueError('A missing gene was not documented by the frozen exporter.')
    for label in ['core_panel','core_text_sensitivity_panel','expanded_panel']:
        if len(set(cfg[label]) & set(genes)) < 2:
            raise ValueError(f'Too few available features for {label}.')
    cfg.update(feature_availability_mode='common_measured_feature_intersection',
               unavailable_exported_features=missing,
               availability_export_membership_sha256=export['membership_sha256'],
               availability_export_counts_sha256=export['files']['counts.npz'],
               availability_reason='Source feature availability only; chosen before model fitting, never slide agreement or inferred phase.')
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    if output.exists():
        raise FileExistsError('Refusing to overwrite an existing prespecified configuration.')
    write_json(output,cfg)
    return {'configuration':str(output),'configuration_sha256':configuration_hash(cfg),
            'unavailable_features':missing,'unavailable_window_genes':sorted(set(cfg['window_genes'])-set(genes)),
            'original_full_panel_recovered':False}


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frozen',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--base',type=Path,default=DEFAULT_CONFIG)
    args=parser.parse_args(argv)
    import json
    print(json.dumps(availability_configuration(args.frozen,args.out,args.base),indent=2))


if __name__=='__main__':
    main()
