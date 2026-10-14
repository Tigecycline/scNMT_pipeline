# version control
from snakemake.utils import min_version
min_version('9.0')

# Python libraries to be used
from os.path import dirname, basename, join
import pandas as pd
import yaml

from resolve_reads import FQID_REGEX, SAMPLE_REGEX, merge_default_config, resolve_reads




# read config and merge with default
configfile: 'snakeconfig.yaml'
config = merge_default_config(config, join(workflow.basedir, 'defaultconfig.yaml'))

sample_to_reads = resolve_reads(config)


# fetch rules according to specified pipeline
include: f'modules/{config['pipeline']}.smk'
# if config['pipeline'] == 'star_umite':
#     include: 'modules/star_umite.smk'
# elif config['pipeline'] == 'salmon':
#     include: 'modules/salmon.smk'
# elif config['pipeline'] == 'biscuit_methscan':
#     include: 'modules/biscuit_methscan.smk'
# else:
#     raise ValueError(f'Invalid pipeline name "{config['pipeline']}"')


# constrain wildcards
wildcard_constraints:
    sample = SAMPLE_REGEX.pattern,
    fqid = FQID_REGEX.pattern


# define output
rule all:
    default_target: True
    input:
        #expand(rules.extract_methylation.output, sample='A1')
        join(config['outdir'], f'{config['dataset']}.{config['pipeline']}.h5ad')
    run:
        # if pipeline successfully finishes, write config to outdir
        from datetime import datetime
        with open(join(config['outdir'], 'last_success_config.yaml'), 'w') as f:
            f.write(
                f'# These are configurations used for the most recent successful run of the pipeline, which was {datetime.today().isoformat(sep=" ", timespec="seconds")}.\n'
            )
            yaml.dump(config, f, sort_keys=False)
